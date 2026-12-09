"""Plan and trace disjoint GPS intervals, then sum their overlapping voxel counts."""
from __future__ import annotations

import math
import mmap
import os
import resource
from bisect import bisect_right
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from .ray_walk import Columns, Walker, sum_block
from .resources import _proc_rss, _rss, available_memory
from .window_input import TRACE_BATCH, TRACE_LIMIT, group_multi, pack_echoes
from .window_jobs import atomic_json, window_files

GIB = 2**30
WORKING_BYTES = 2 * GIB
# Concatenation briefly holds two 24-byte copies per echo. The indirect
# sort needs an index and workspace, while grouping only expands one batch.
FRAGMENT_BYTES = 64
COUNT_BYTES = 12
COLUMN_BYTES = 24
MAX_WINDOWS = 10_000


@dataclass(frozen=True)
class TimeWindow:
    lower: float
    upper: float
    bounds: tuple[slice, slice, slice]
    blocks: tuple
    echoes: int
    count_cells: int
    owned: bool = False  # an XY tile of a partition: rays that miss it are skipped

    @property
    def shape(self):
        return tuple(part.stop - part.start for part in self.bounds)

    @property
    def memory(self):
        return (WORKING_BYTES + COUNT_BYTES * self.count_cells + COLUMN_BYTES * math.prod(self.shape[:2])
                + FRAGMENT_BYTES * self.echoes)


def _path_bounds(block, lower, upper, time, xyz, pathset=None):
    first, last = max(lower, block.time_min), min(upper, block.time_max)
    if pathset is not None:
        return pathset.bounds(first, last)
    left, right = np.searchsorted(time, [first, last])
    endpoints = np.array([np.interp([first, last], time, axis) for axis in xyz.T]).T
    points = np.concatenate((endpoints, xyz[left:right]))
    return points.min(axis=0), points.max(axis=0)


def _ray_bounds(block, lower, upper, grid, time, xyz, pathset=None):
    """Conservatively enclose rays up to the original grid exit."""
    sensor_lo, sensor_hi = _path_bounds(block, lower, upper, time, xyz, pathset)
    grid_lo, grid_hi = grid.origin, grid.origin + np.array(grid.shape) * grid.voxel
    echo_lo = block.lower
    echo_hi = block.upper + grid.voxel * 1e-7
    direction_lo, direction_hi = echo_lo - sensor_hi, echo_hi - sensor_lo
    limits = np.full(3, np.inf)
    forward, backward = direction_lo > 0, direction_hi < 0
    limits[forward] = np.maximum(0., grid_hi[forward] - echo_lo[forward]) / direction_lo[forward]
    limits[backward] = np.maximum(0., echo_hi[backward] - grid_lo[backward]) / -direction_hi[backward]
    extension = limits.min()
    if not np.isfinite(extension):
        return grid_lo, grid_hi
    low = np.minimum(sensor_lo, echo_lo + extension * np.minimum(direction_lo, 0))
    high = np.maximum(sensor_hi, echo_hi + extension * np.maximum(direction_hi, 0))
    return np.maximum(grid_lo, low), np.minimum(grid_hi, high)


def _plan_window(index, grid, time, xyz, lower, upper, layer_ranges, pathset=None):
    files = tuple(tuple(block for block in blocks if block.overlaps(lower, upper)) for blocks in index.blocks)
    blocks = [block for file in files for block in file]
    if not blocks:
        return None
    bounds = np.asarray([_ray_bounds(block, lower, upper, grid, time, xyz, pathset) for block in blocks])
    start = np.maximum(0, np.floor((bounds[:, 0].min(axis=0) - grid.origin) / grid.voxel).astype(int) - 1)
    stop = np.minimum(grid.shape, np.floor((bounds[:, 1].max(axis=0) - grid.origin) / grid.voxel).astype(int) + 2)
    extent = tuple(slice(int(lo), int(hi)) for lo, hi in zip(start, stop))
    cells = Columns.from_bounds(extent, *layer_ranges).cells
    return TimeWindow(lower, upper, extent, files, sum(block.stop - block.start for block in blocks), cells)


def plan(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset=None, stats=None):
    """GPS-time windows over the whole extent, or XY tiles when time windows would store the grid many times."""
    stats = {} if stats is None else stats
    try:
        windows = _plan_time(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset)
        time_bytes = sum(COUNT_BYTES * window.count_cells for window in windows)
    except ValueError:
        windows, time_bytes = None, None
    stats["time_window_count_bytes"] = time_bytes
    if windows is not None and time_bytes <= TILE_SWITCH_BYTES:
        stats["partition"] = "gps_time"
        return windows
    stats["partition"] = "xy_tiles"
    return _plan_tiles(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset)


# Time windows each cover most of the grid, so their counts repeat it once per window.
# Above this total, trace XY tiles instead: every voxel column is counted in one tile only.
TILE_SWITCH_BYTES = int(float(os.environ.get("TRAJECTORY_OCCLUSION_TILE_SWITCH_GIB", 8)) * GIB)
TILE_COUNT_BYTES = int(float(os.environ.get("TRAJECTORY_OCCLUSION_TILE_GIB", 1)) * GIB)  # count storage per tile


def _plan_tiles(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset=None):
    """Tile the XY extent so each tile's counts fit TILE_COUNT_BYTES, with at least ``slots`` tiles.

    Each tile reads only the blocks whose rays can reach it and counts only its own columns. Rays still step
    through the whole grid, so the counts equal those of whole-grid windows."""
    lower, upper = time_bounds
    first, stop = layer_ranges
    cells = np.maximum(0, stop - first).astype(np.int64)
    blocks = [(file, block) for file, file_blocks in enumerate(index.blocks) for block in file_blocks
              if block.overlaps(lower, upper)]
    if not blocks:
        return []
    reach = np.empty((len(blocks), 2, 2), np.int64)  # per block: column range in x and y its rays can touch
    for number, (_, block) in enumerate(blocks):
        low, high = _ray_bounds(block, lower, upper, grid, time, xyz, pathset)
        reach[number, 0] = np.maximum(0, np.floor((low[:2] - grid.origin[:2]) / grid.voxel).astype(int) - 1)
        reach[number, 1] = np.minimum(grid.shape[:2], np.floor((high[:2] - grid.origin[:2]) / grid.voxel).astype(int) + 2)
    sizes = np.array([block.stop - block.start for _, block in blocks], np.int64)
    files = len(index.blocks)

    def window(x0, x1, y0, y1, t0=lower, t1=upper):
        hit = ((reach[:, 0, 0] < x1) & (reach[:, 1, 0] > x0) & (reach[:, 0, 1] < y1) & (reach[:, 1, 1] > y0))
        chosen = [[] for _ in range(files)]
        echoes = 0
        for number in np.flatnonzero(hit):
            file, block = blocks[number]
            if block.overlaps(t0, t1):
                chosen[file].append(block)
                echoes += int(sizes[number])
        bounds = (slice(x0, x1), slice(y0, y1), slice(0, grid.shape[2]))
        return TimeWindow(t0, t1, bounds, tuple(map(tuple, chosen)), echoes, int(cells[x0:x1, y0:y1].sum()), True)

    tiles = [window(0, grid.shape[0], 0, grid.shape[1])]
    while True:
        tiles.sort(key=lambda tile: tile.count_cells)
        largest = tiles[-1]
        if COUNT_BYTES * largest.count_cells <= TILE_COUNT_BYTES and len(tiles) >= slots:
            break
        xs, ys, _ = largest.bounds
        if xs.stop - xs.start < 2 and ys.stop - ys.start < 2:
            break
        tiles.pop()
        # Halve the longer side at its median count cell, so both halves carry similar memory.
        if xs.stop - xs.start >= ys.stop - ys.start:
            profile = cells[xs, ys].sum(axis=1)
            cut = xs.start + int(np.clip(np.searchsorted(np.cumsum(profile), profile.sum() / 2), 1, len(profile) - 1))
            parts = (window(xs.start, cut, ys.start, ys.stop), window(cut, xs.stop, ys.start, ys.stop))
        else:
            profile = cells[xs, ys].sum(axis=0)
            cut = ys.start + int(np.clip(np.searchsorted(np.cumsum(profile), profile.sum() / 2), 1, len(profile) - 1))
            parts = (window(xs.start, xs.stop, ys.start, cut), window(xs.start, xs.stop, cut, ys.stop))
        tiles.extend(part for part in parts if part.echoes)
        if len(tiles) >= MAX_WINDOWS:
            raise ValueError("The occlusion tiles exceed the window limit. Increase --voxel or restrict the acquisition.")
    # A tile with too many echoes for one worker is traced in consecutive GPS intervals over the same columns.
    result = []
    pending = tiles[::-1]
    while pending:
        tile = pending.pop()
        if tile.memory <= budget and tile.echoes <= TRACE_LIMIT:
            result.append(tile)
            continue
        middle = tile.lower / 2 + tile.upper / 2
        if not tile.lower < middle < tile.upper or len(result) + len(pending) >= MAX_WINDOWS - 1:
            raise ValueError("An occlusion tile exceeds the occlusion grid memory or native echo budget. "
                             "Increase --voxel or --grid-memory-gib, or restrict the acquisition.")
        xs, ys, _ = tile.bounds
        for t0, t1 in ((tile.lower, middle), (middle, tile.upper)):
            part = window(xs.start, xs.stop, ys.start, ys.stop, t0, t1)
            if part.echoes:
                pending.append(part)
    return result


def _plan_time(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset=None):
    if budget <= WORKING_BYTES:
        raise ValueError("The occlusion job lacks memory for one GPS-time worker.")
    lower, upper = time_bounds
    samples = [block.sample for blocks in index.blocks for block in blocks
               if block.sample is not None and block.overlaps(lower, upper)]
    if samples and slots > 1:
        seconds = np.concatenate(samples)
        seconds = seconds[(lower <= seconds) & (seconds < upper)]
        cuts = np.quantile(seconds, np.arange(1, slots) / slots) if len(seconds) else []
        edges = np.unique(np.r_[lower, cuts, upper])
    else:
        edges = np.unique(np.linspace(lower, upper, slots + 1))
    pending = list(zip(edges[:-1], edges[1:]))[::-1]
    windows = []
    while pending:
        lower, upper = pending.pop()
        window = _plan_window(index, grid, time, xyz, lower, upper, layer_ranges, pathset)
        if window is None:
            continue
        if window.memory <= budget and window.echoes <= TRACE_LIMIT:
            windows.append(window)
            continue
        middle = lower / 2 + upper / 2
        if not lower < middle < upper or len(windows) + len(pending) >= MAX_WINDOWS - 1:
            raise ValueError("A GPS-time window exceeds the occlusion grid memory or native echo budget. "
                             "Increase --voxel or --grid-memory-gib, or restrict the acquisition.")
        pending.extend(((middle, upper), (lower, middle)))
    return windows


def init_worker(index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset=None):
    global _CONTEXT
    _CONTEXT = index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset


def trace_window(number, window):
    index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset = _CONTEXT
    start_wall, start_cpu = perf_counter(), process_time()
    try:
        Path("/proc/self/clear_refs").write_text("5", encoding="ascii")
    except OSError:
        pass
    columns = Columns.from_bounds(window.bounds, *layer_ranges)
    destination, marker = window_files(work, number)
    pending = destination.with_suffix(".part")
    counts = np.lib.format.open_memmap(pending, mode="w+", dtype=np.uint32, shape=(columns.cells, 3))
    tracer = Walker(grid, columns, counts, owned=window.owned)
    decoded = recovered = unpaired = traced = unassigned = 0
    for file, blocks in enumerate(window.blocks):
        fragments = []
        scales, offsets = None, None
        for chunk in index.read(file, blocks):
            decoded += len(chunk)
            scales, offsets = chunk.scales, chunk.offsets
            t = chunk.gps_time
            keep = (t >= window.lower) & (t < window.upper)
            if not keep.any():
                continue
            force_single = file in single_files
            one = (np.ones(len(t), bool) if force_single else
                   (np.asarray(chunk.return_number) <= 1) & (np.asarray(chunk.number_of_returns) <= 1))
            single = keep & one
            if single.any() and pathset is not None:
                which = np.full(len(t), -1, np.int64)
                which[single] = pathset.assign(t[single], file, np.asarray(chunk.point_source_id)[single])
                unassigned += int(np.count_nonzero(single & (which < 0)))
                single &= which >= 0
            if single.any():
                seconds = t[single]
                coords = [axis[single] * scale + offset + grid.voxel * 1e-7 for axis, scale, offset in
                          zip((chunk.X, chunk.Y, chunk.Z), scales, offsets)]
                tracer.add(coords, _positions(seconds, time, xyz) if pathset is None
                           else pathset.positions(seconds, which[single]))
                traced += len(seconds)
            if (keep & ~one).any():
                # Group in acquisition order before selecting this window.
                # Removing other GPS times first can turn separated echoes
                # into an apparently consecutive multi-return pulse.
                records = pack_echoes(chunk, ~one & (t >= coverage[0]) & (t < coverage[1]))
                sizes, complete = group_multi(records, acquisition_order=True)
                first = np.cumsum(sizes) - sizes
                clocks = records["time"][first]
                selected = (clocks >= window.lower) & (clocks < window.upper)
                paired = selected & complete
                if paired.any():
                    done, skipped = _trace_multi(tracer, records[np.repeat(paired, sizes)], sizes[paired],
                                                 scales, offsets, grid.voxel, time, xyz, pathset, file)
                    traced += done
                    unassigned += skipped
                if (selected & ~complete).any():
                    fragments.append(records[np.repeat(selected & ~complete, sizes)])
        if fragments:
            records = np.concatenate(fragments)
            fragments.clear()
            joined = skipped_fragments = 0
            for batch in _sorted_fragments(records):
                sizes, complete = group_multi(batch, acquisition_order=False)
                if complete.any():
                    paired = np.repeat(complete, sizes)
                    done, skipped = _trace_multi(tracer, batch[paired], sizes[complete], scales, offsets, grid.voxel,
                                                 time, xyz, pathset, file)
                    joined += done + skipped
                    skipped_fragments += skipped
                    unassigned += skipped
            recovered += joined
            unpaired += len(records) - joined
            traced += joined - skipped_fragments
            del records
    traversed, missing = map(int, tracer.stats)
    del tracer
    counts.flush()
    del counts
    with pending.open("rb") as stream:
        os.fsync(stream.fileno())
    pending.replace(destination)
    data = dict(window=number + 1, gps_from=window.lower, gps_until=window.upper, points_read=decoded,
                echoes_traced=traced, recovered_echoes=recovered, unpaired_echoes=unpaired,
                traversed_pulses=traversed, missing_returns=missing,
                **({"unassigned_echoes": unassigned} if pathset is not None else {}),
                grid_shape=window.shape, grid_voxels=math.prod(window.shape), count_voxels=columns.cells,
                wall_seconds=perf_counter() - start_wall, cpu_seconds=process_time() - start_cpu,
                peak_rss_bytes=_proc_rss('self', 'VmHWM') or _rss(), bytes_written=destination.stat().st_blocks * 512)
    atomic_json(marker, data)
    return data


def _sorted_fragments(records):
    order = np.lexsort((records["returns"] & 15, records["channel"], records["source"], records["time"]))

    def key(index):
        point = records[index]
        return point["time"], point["source"], point["channel"]

    start = 0
    while start < len(order):
        stop = min(start + TRACE_BATCH, len(order))
        batch = records[order[start:stop]]
        if stop < len(order) and (last := key(order[stop - 1])) == key(order[stop]):
            # Preserve a complete time/source/channel group across batch edges.
            different = np.flatnonzero((batch["time"] != last[0]) | (batch["source"] != last[1])
                                       | (batch["channel"] != last[2]))
            if not len(different):
                # A group of this size cannot describe a LAS pulse. Its echoes
                # still count toward the original fragment total.
                start = bisect_right(order, last, lo=stop, key=key)
                continue
            batch = batch[:different[-1] + 1]
            stop = start + len(batch)
        yield batch
        start = stop


def _positions(seconds, time, xyz):
    return (np.interp(seconds, time, axis) for axis in xyz.T)


def _trace_multi(tracer, records, sizes, scales, offsets, voxel, time, xyz, pathset=None, file=0):
    """Trace complete pulses; with several paths, only pulses whose segment has a path. Returns echoes traced and
    echoes skipped for lack of a path."""
    skipped = 0
    which = None
    if pathset is not None:
        starts = np.r_[0, np.cumsum(sizes)[:-1]]
        which = pathset.assign(records["time"][starts], file, records["source"][starts])
        keep = which >= 0
        if not keep.all():
            skipped = int(sizes[~keep].sum())
            records, sizes, which = records[np.repeat(keep, sizes)], sizes[keep], which[keep]
        if not len(sizes):
            return 0, skipped
    points = [records[axis] * scale + offset + voxel * 1e-7
              for axis, scale, offset in zip(("x", "y", "z"), scales, offsets)]
    pulses = np.r_[0, np.cumsum(sizes, dtype=np.int32)].astype(np.int32, copy=False)
    rn = records["returns"] & 15
    seconds = records["time"][pulses[:-1]]
    tracer.add(points, _positions(seconds, time, xyz) if pathset is None else pathset.positions(seconds, which), rn, pulses)
    return int(sizes.sum()), skipped


def count_blocks(work, windows, layer_ranges):
    """Build a reader for individual product blocks with shared, read-only count maps."""
    def open_window(number):
        values = np.load(window_files(work, number)[0], mmap_mode="r", allow_pickle=False)
        return Columns.from_bounds(windows[number].bounds, *layer_ranges), values

    # An XY tile can overlap every time window. A small LRU then rebuilds
    # whole-window column offsets on nearly every lookup. Retain all the
    # offsets and virtual maps when the job has room for them.
    sizes = [12 * math.prod(window.shape[:2]) + 8 for window in windows]
    cache_bytes = available_memory() // 2
    fd_limit, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
    map_limit = len(windows) if fd_limit == resource.RLIM_INFINITY else max(1, fd_limit - 64)
    if len(windows) <= map_limit and sum(sizes) <= cache_bytes:
        stored = tuple(open_window(number) for number in range(len(windows))).__getitem__
    else:
        stored = lru_cache(maxsize=max(1, min(32, map_limit, cache_bytes // max(sizes))))(open_window)

    # Mapped count pages stay resident until unmapped. When the counts exceed a quarter of the job's memory,
    # drop each window's pages after use; they are clean and re-read from the page cache when needed.
    release = sum(window_files(work, number)[0].stat().st_size for number in range(len(windows))) > cache_bytes // 2

    def read(block):
        start = np.array([part.start for part in block], dtype=np.int32)
        stop = np.array([part.stop for part in block], dtype=np.int32)
        counts = np.zeros((*tuple(stop - start), 3), np.uint64)
        for number, window in enumerate(windows):
            if any(a.start >= b.stop or b.start >= a.stop for a, b in zip(window.bounds, block)):
                continue
            columns, values = stored(number)
            sum_block(columns, values, start, stop, counts)
            if release and getattr(values, "_mmap", None) is not None:
                values._mmap.madvise(mmap.MADV_DONTNEED)
        if counts.max(initial=0) > np.iinfo(np.uint32).max:
            raise ValueError("Too many pulses traversed a voxel for the 32-bit output count.")
        return np.moveaxis(counts.astype(np.uint32), -1, 0)

    return read


def summed_counts(work, windows, blocks, layer_ranges):
    read = count_blocks(work, windows, layer_ranges)
    for block in blocks:
        yield block[:2], block[2], read(block)
