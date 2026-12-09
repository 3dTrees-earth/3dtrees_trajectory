"""Process resource accounting and the CPU budget of a Galaxy or local job."""
from __future__ import annotations

import os
import resource
import sys
from concurrent.futures.process import BrokenProcessPool
from contextlib import contextmanager
from errno import ENOMEM
from pathlib import Path
from threading import Event, Thread
from time import perf_counter

CGROUP = Path("/sys/fs/cgroup")


class OutOfMemory(MemoryError):
    """A stage ran out of memory or lost a worker to an apparent OOM kill."""


def memory_failure(error: Exception) -> str | None:
    if (isinstance(error, (MemoryError, BrokenProcessPool))
            or isinstance(error, OSError) and error.errno == ENOMEM
            or type(error).__name__ == "CPLE_OutOfMemoryError"):
        return str(error) or type(error).__name__
    detail = str(error)
    message = detail.lower()
    if "std::bad_alloc" in message or message.startswith(
        ("out of memory", "cannot allocate memory", "failed to allocate memory", "memory allocation failed")
    ):
        return detail
    if isinstance(error.__cause__, Exception):
        return memory_failure(error.__cause__)
    return None


def raise_if_oom(error: Exception) -> None:
    if detail := memory_failure(error):
        raise OutOfMemory(detail) from error


def _read(path: Path) -> str:
    try:
        return path.read_text(encoding="ascii").strip()
    except OSError:
        return ""


def _cgroup() -> Path | None:
    for line in _read(Path("/proc/self/cgroup")).splitlines():
        if line.startswith("0::/"):
            # A private cgroup namespace (as in Docker) exposes its root as '/'.
            group = CGROUP / line[4:]
            if group.is_dir() and group.is_relative_to(CGROUP) and ".." not in group.parts:
                return group
    return None


def _limit(value: str) -> int | None:
    return int(value) if value.isascii() and value.isdecimal() else None


def decoding_threads(requested: int | None) -> int:
    """Limit work to Galaxy slots, CPU affinity, and any ancestor cgroup v2 quota."""
    configured = _limit(os.environ.get("GALAXY_SLOTS", "")) or None
    budgets = [requested or configured or 10]
    if configured is not None:
        budgets.append(configured)
    if hasattr(os, "sched_getaffinity"):
        budgets.append(len(os.sched_getaffinity(0)))
    else:
        budgets.append(os.cpu_count() or 1)
    group = _cgroup()
    if group is not None:
        for path in (group, *group.parents):
            if not path.is_relative_to(CGROUP):
                break
            quota, _, period = _read(path / "cpu.max").partition(" ")
            if _limit(quota) is not None and _limit(period):
                budgets.append(max(1, int(quota) // int(period)))
    return min(budgets)


def available_memory() -> int:
    """Additional job memory, accounting for current non-reclaimable cgroup usage."""
    system = _read(Path("/proc/meminfo"))
    available = next((int(line.split()[1]) * 1024 for line in system.splitlines()
                      if line.startswith("MemAvailable:")), None)
    limits = [available] if available is not None else []
    group = _cgroup()
    if group is not None:
        for path in (group, *group.parents):
            if not path.is_relative_to(CGROUP):
                break
            maximum, current = (_limit(_read(path / name)) for name in ("memory.max", "memory.current"))
            if maximum is None or current is None:
                continue
            cache = dict(line.split() for line in _read(path / "memory.stat").splitlines())
            clean_file = ("inactive_file", "active_file")
            pending_io = ("file_dirty", "file_writeback")
            reclaimable = max(0, sum(int(cache.get(key, 0)) for key in clean_file)
                              - sum(int(cache.get(key, 0)) for key in pending_io))
            limits.append(maximum - max(0, current - reclaimable))
    if not limits:
        return 16 * 2**30
    limit = min(limits)
    return max(0, limit - min(4 * 2**30, max(256 * 2**20, limit // 10)))


def _cpu_seconds() -> float:
    return sum(usage.ru_utime + usage.ru_stime for usage in
               (resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)))


def _rss(kind=resource.RUSAGE_SELF) -> int:
    value = resource.getrusage(kind).ru_maxrss
    return value if sys.platform == "darwin" else value * 1024


def _proc_rss(pid: int | str, key: str) -> int:
    for line in _read(Path(f"/proc/{pid}/status")).splitlines():
        if line.startswith(f"{key}:"):
            return int(line.split()[1]) * 1024
    return 0


def _allocated_bytes(root: Path) -> int:
    """Sample only the active job's private scratch directory."""
    total = 0
    for directory, _, names in os.walk(root):
        for name in names:
            try:
                total += (Path(directory) / name).stat().st_blocks * 512
            except FileNotFoundError:
                pass
    return total


class RunResources:
    def __init__(self) -> None:
        self.start_wall = perf_counter()
        self.start_cpu = _cpu_seconds()
        self.group = _cgroup()
        self.start_group_cpu = self._group_cpu()
        self.peak = 0
        self.anon_peak = 0  # private memory (RssAnon) of the job and its workers: what the job really needs
        self.stages = []

    @contextmanager
    def stage(self, name: str, *, children: bool = False, worker_details: bool = True, scratch: Path | None = None):
        start_wall, start_cpu = perf_counter(), _cpu_seconds()
        self.peak = max(self.peak, _rss())
        try:
            Path("/proc/self/clear_refs").write_text("5", encoding="ascii")
            reset = True
        except OSError:
            reset = False
        child_peak_start = _rss(resource.RUSAGE_CHILDREN)
        child_peak = 0
        aggregate_peak = 0
        anon_peak = _proc_rss("self", "RssAnon")
        scratch_peak = _allocated_bytes(scratch) if scratch is not None else 0
        stop = Event()

        def monitor_resources():
            nonlocal child_peak, aggregate_peak, scratch_peak, anon_peak
            tasks = Path("/proc/self/task")
            while not stop.is_set():
                pids = set()
                if tasks.is_dir():
                    for task in tasks.iterdir():
                        pids.update(_read(task / "children").split())
                anon_peak = max(anon_peak, _proc_rss("self", "RssAnon") + sum(_proc_rss(pid, "RssAnon") for pid in pids))
                if not children:
                    pids = set()
                for pid in pids:
                    child_peak = max(child_peak, _proc_rss(pid, "VmHWM"))
                if children:
                    aggregate_peak = max(aggregate_peak, _proc_rss("self", "VmRSS")
                                         + sum(_proc_rss(pid, "VmRSS") for pid in pids))
                if scratch is not None:
                    scratch_peak = max(scratch_peak, _allocated_bytes(scratch))
                stop.wait(0.25 if scratch is not None else 0.1)

        monitor = Thread(target=monitor_resources, daemon=True)
        if monitor is not None:
            monitor.start()
        stage = {"name": name, "start_seconds": round(start_wall - self.start_wall, 6)}
        try:
            yield stage
        finally:
            if monitor is not None:
                stop.set()
                monitor.join()
            peak = (_proc_rss("self", "VmHWM") if reset else 0) or _rss()
            reaped_peak = _rss(resource.RUSAGE_CHILDREN)
            if children and reaped_peak > child_peak_start:
                child_peak = max(child_peak, reaped_peak)
            self.peak = max(self.peak, peak, child_peak)
            self.anon_peak = max(self.anon_peak, anon_peak)
            stage["peak_anon_bytes"] = anon_peak
            stage.update(wall_seconds=round(perf_counter() - start_wall, 6),
                         cpu_seconds=round(_cpu_seconds() - start_cpu, 6),
                         peak_rss_bytes=max(peak, child_peak), rss_scope="stage" if reset else "process-lifetime")
            if children and worker_details:
                stage["child_peak_rss_bytes"] = child_peak
                stage["sampled_aggregate_rss_bytes"] = max(aggregate_peak, peak, child_peak)
            elif children:
                stage["peak_rss_bytes"] = max(aggregate_peak, peak, child_peak)
            if scratch is not None:
                stage["sampled_peak_scratch_bytes"] = max(scratch_peak, _allocated_bytes(scratch))
            self.stages.append(stage)

    def _group_cpu(self) -> int | None:
        if self.group is not None:
            for line in _read(self.group / "cpu.stat").splitlines():
                key, _, value = line.partition(" ")
                if key == "usage_usec":
                    return _limit(value)
        return None

    def report(self, threads: int | None, points_read: int) -> dict:
        data = {
            "wall_seconds": round(perf_counter() - self.start_wall, 6),
            "cpu_seconds": round(_cpu_seconds() - self.start_cpu, 6),
            "peak_rss_bytes": max(self.peak, _rss()),
            "peak_anon_bytes": max(self.anon_peak, _proc_rss("self", "RssAnon")),
            "points_read": points_read,
            "decoding_threads": threads,
        }
        if self.group is not None:
            end_cpu = self._group_cpu()
            cpu_seconds = None
            if end_cpu is not None and self.start_group_cpu is not None:
                cpu_seconds = (end_cpu - self.start_group_cpu) / 1_000_000
            data["cgroup_v2"] = {
                "memory_current_bytes": _limit(_read(self.group / "memory.current")),
                "memory_peak_bytes": _limit(_read(self.group / "memory.peak")),
                "memory_limit_bytes": _limit(_read(self.group / "memory.max")),
                "cpu_seconds": cpu_seconds,
            }
        return data
