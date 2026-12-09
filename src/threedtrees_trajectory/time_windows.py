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
    return _plan_tiles(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset, stats)


# Time windows each cover most of the grid, so their counts repeat it once per window.
# Above this total, trace XY tiles instead: every voxel column is counted in one tile only.
TILE_SWITCH_BYTES = int(float(os.environ.get("TRAJECTORY_OCCLUSION_TILE_SWITCH_GIB", 8)) * GIB)
TILE_COUNT_BYTES = int(float(os.environ.get("TRAJECTORY_OCCLUSION_TILE_GIB", 1)) * GIB)  # count storage per tile


def _plan_tiles(index, grid, time, xyz, time_bounds, slots, budget, layer_ranges, pathset=None, stats=None):
    """Square XY tiles whose counts fit about TILE_COUNT_BYTES, at least ``slots`` of them.

    A first pass decodes the cloud once and spills each pulse to every tile its ray can reach (``spill_window``);
    each tile then traces only its own pulses (``trace_tile``). Rays still step through the whole grid, so the
    counts equal those of whole-grid windows. Tiles without stored count cells are left out."""
    lower, upper = time_bounds
    first, stop = layer_ranges
    nx, ny = grid.shape[:2]
    cells = np.maximum(0, stop - first)
    # As few tiles as the count budget allows (each tile re-steps rays crossing its edge and adds a product
    # window), but at least one per worker. Sparse plots get larger tiles.
    total = COUNT_BYTES * int(cells.sum(dtype=np.int64))
    wanted = max(slots, -(-total // TILE_COUNT_BYTES))
    side = max(8, math.ceil(math.sqrt(nx * ny / wanted)))
    while side > 8 and int(np.count_nonzero(_tile_sums(cells, side))) < min(wanted, slots):
        side = max(8, side * 3 // 4)
    tiles, numbers = [], np.full((-(-nx // side), -(-ny // side)), -1, np.int32)
    for tx, x0 in enumerate(range(0, nx, side)):
        column_cells = cells[x0:x0 + side].astype(np.int64)
        for ty, y0 in enumerate(range(0, ny, side)):
            count = int(column_cells[:, y0:y0 + side].sum())
            if count:
                numbers[tx, ty] = len(tiles)
                bounds = (slice(x0, min(nx, x0 + side)), slice(y0, min(ny, y0 + side)), slice(0, grid.shape[2]))
                tiles.append(TimeWindow(lower, upper, bounds, (), 0, count, True))
    if len(tiles) >= MAX_WINDOWS:
        raise ValueError("The occlusion tiles exceed the window limit. Increase --voxel or restrict the acquisition.")
    if stats is not None:
        stats.update(tile_side_columns=side, tile_numbers=numbers)
    return tiles


def _tile_sums(cells, side):
    nx, ny = cells.shape
    return np.add.reduceat(np.add.reduceat(cells.astype(np.int64), np.arange(0, nx, side), axis=0),
                           np.arange(0, ny, side), axis=1)


SPILL_ECHOES = 200_000_000  # echoes per decoding window of the spill pass
SPILL_FLUSH_BYTES = 2**20  # per tile buffer of a spill worker (hundreds of tiles on large flights)


@dataclass(frozen=True)
class SpillWindow:
    lower: float
    upper: float
    blocks: tuple
    echoes: int

    @property
    def memory(self):
        return WORKING_BYTES + FRAGMENT_BYTES * self.echoes


def plan_spill(index, time_bounds, slots):
    """GPS-time windows that decode each block once for the tile spill."""
    lower, upper = time_bounds
    samples = [block.sample for blocks in index.blocks for block in blocks
               if block.sample is not None and block.overlaps(lower, upper)]
    total = sum(block.stop - block.start for blocks in index.blocks for block in blocks if block.overlaps(lower, upper))
    count = max(slots, -(-total // SPILL_ECHOES))
    if samples:
        seconds = np.concatenate(samples)
        seconds = seconds[(lower <= seconds) & (seconds < upper)]
        cuts = np.quantile(seconds, np.arange(1, count) / count) if len(seconds) else []
        edges = np.unique(np.r_[lower, cuts, upper])
    else:
        edges = np.unique(np.linspace(lower, upper, count + 1))
    pending, windows = list(zip(edges[:-1], edges[1:]))[::-1], []
    while pending:
        t0, t1 = pending.pop()
        files = tuple(tuple(block for block in blocks if block.overlaps(t0, t1)) for blocks in index.blocks)
        echoes = sum(block.stop - block.start for blocks in files for block in blocks)
        if not echoes:
            continue
        middle = t0 / 2 + t1 / 2
        if echoes > TRACE_LIMIT and t0 < middle < t1:
            pending.extend(((middle, t1), (t0, middle)))
            continue
        windows.append(SpillWindow(t0, t1, files, echoes))
    return windows


def init_spill(index, grid, time, xyz, work, single_files, coverage, pathset, side, numbers, collinear=False,
               cleanup=False):
    global _SPILL, _COLLINEAR, _CLEANUP
    _SPILL = index, grid, time, xyz, work, single_files, coverage, pathset, side, numbers
    _COLLINEAR, _CLEANUP = collinear, cleanup


def spill_folder(work, number):
    return work / "spill" / f"w{number:05d}"


def spill_window(number, window):
    """Decode one GPS-time window and append its pulses to the spill file of every tile their rays can reach."""
    index, grid, time, xyz, work, single_files, coverage, pathset, side, numbers = _SPILL
    start_wall, start_cpu = perf_counter(), process_time()
    _reset_peak()
    folder = spill_folder(work, number)
    if folder.exists():
        for stale in folder.iterdir():
            stale.unlink()
    folder.mkdir(parents=True, exist_ok=True)
    sink = _TileSpill(grid, side, numbers, folder)
    fed = _feed(window, sink, index, grid, time, xyz, single_files, coverage, pathset)
    sink.close()
    destination, marker = window_files(work / "spill", number)
    np.save(destination, np.zeros((0, 3), np.uint32))
    data = dict(window=number + 1, gps_from=window.lower, gps_until=window.upper, **fed,
                spilled_pulses=sink.pulses, spilled_tile_pulses=sink.tile_pulses, spill_bytes=sink.bytes,
                wall_seconds=perf_counter() - start_wall, cpu_seconds=process_time() - start_cpu,
                peak_rss_bytes=_proc_rss('self', 'VmHWM') or _rss(), bytes_written=sink.bytes)
    if pathset is None:
        data.pop("unassigned_echoes")
    atomic_json(marker, data)
    return data


class _TileSpill:
    """Stand-in for a Walker: route each pulse to the tiles whose columns its ray can pass over."""

    SINGLE, MULTI = 0, 1

    def __init__(self, grid, side, numbers, folder):
        self.lower = np.asarray(grid.origin, np.float64)
        self.upper = self.lower + np.array(grid.shape) * grid.voxel
        self.voxel, self.shape = grid.voxel, np.array(grid.shape[:2])
        self.side, self.numbers, self.folder = side, numbers, folder
        self.buffers, self.sizes = {}, {}
        self.pulses = self.tile_pulses = self.bytes = 0

    def add(self, coordinates, sensors, returns=None, pulses=None):
        coords = np.column_stack(coordinates)
        sensor = np.column_stack(tuple(sensors))
        last = coords if pulses is None else coords[pulses[1:] - 1]
        direction = last - sensor
        direction[direction == 0.0] = np.finfo(np.float64).tiny  # as the walker does
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            a, b = (self.lower - sensor) / direction, (self.upper - sensor) / direction
            enter = np.maximum(np.minimum(a, b).max(axis=1), 0.0)
            leave = np.maximum(a, b).min(axis=1)
        valid = np.isfinite(direction).all(axis=1) & np.isfinite(enter) & (enter <= leave)
        self.pulses += len(sensor)
        if not valid.any():
            return
        ids = np.flatnonzero(valid)
        ends = (sensor[ids, None, :2] + np.stack((enter[ids], leave[ids]), axis=1)[:, :, None]
                * direction[ids, None, :2])
        low = np.floor((ends.min(axis=1) - self.lower[:2]) / self.voxel).astype(np.int64) - 1
        high = np.floor((ends.max(axis=1) - self.lower[:2]) / self.voxel).astype(np.int64) + 1
        np.clip(low, 0, self.shape - 1, out=low)
        np.clip(high, 0, self.shape - 1, out=high)
        t0, t1 = low // self.side, high // self.side
        spans = t1 - t0 + 1
        many = spans[:, 0] * spans[:, 1]
        pulse = np.repeat(np.arange(len(ids)), many)
        step = np.arange(len(pulse)) - np.repeat(np.cumsum(many) - many, many)
        tx = t0[pulse, 0] + step // spans[pulse, 1]
        ty = t0[pulse, 1] + step % spans[pulse, 1]
        tile = self.numbers[tx, ty]
        keep = tile >= 0
        tile, pulse = tile[keep], ids[pulse[keep]]
        self.tile_pulses += len(pulse)
        order = np.argsort(tile, kind="stable")
        tile, pulse = tile[order], pulse[order]
        bounds = np.flatnonzero(np.r_[True, tile[1:] != tile[:-1], True])
        sizes = None if pulses is None else np.diff(pulses)
        for start, stop in zip(bounds[:-1], bounds[1:]):
            chosen = pulse[start:stop]
            if pulses is None:
                chunk = (self.SINGLE, coords[chosen], sensor[chosen], None, None)
            else:
                counts = sizes[chosen]
                echoes = np.repeat(pulses[chosen], counts) + (np.arange(int(counts.sum()))
                                                               - np.repeat(np.cumsum(counts) - counts, counts))
                chunk = (self.MULTI, coords[echoes], sensor[chosen], returns[echoes],
                         np.r_[0, np.cumsum(counts)].astype(np.int32))
            self._append(int(tile[start]), chunk)

    def _append(self, tile, chunk):
        self.buffers.setdefault(tile, []).append(chunk)
        size = self.sizes.get(tile, 0) + sum(part.nbytes for part in chunk[1:] if part is not None)
        self.sizes[tile] = size
        if size >= SPILL_FLUSH_BYTES:
            self._flush(tile)

    def _flush(self, tile):
        chunks = self.buffers.pop(tile, [])
        self.sizes.pop(tile, None)
        if not chunks:
            return
        with (self.folder / f"t{tile:05d}.bin").open("ab") as stream:
            start = stream.seek(0, os.SEEK_END)
            for kind, coords, sensor, returns, pulses in chunks:
                np.array([kind, len(coords), len(sensor), 0], np.int64).tofile(stream)
                np.ascontiguousarray(coords, np.float64).tofile(stream)
                np.ascontiguousarray(sensor, np.float64).tofile(stream)
                if kind == self.MULTI:
                    np.ascontiguousarray(returns, np.uint8).tofile(stream)
                    pulses.tofile(stream)
            self.bytes += stream.tell() - start

    def close(self):
        for tile in list(self.buffers):
            self._flush(tile)


def _read_spill(path):
    with path.open("rb") as stream:
        while True:
            header = np.fromfile(stream, np.int64, 4)
            if len(header) < 4:
                return
            kind, echoes, pulses, _ = map(int, header)
            coords = np.fromfile(stream, np.float64, 3 * echoes).reshape(echoes, 3)
            sensor = np.fromfile(stream, np.float64, 3 * pulses).reshape(pulses, 3)
            if kind == _TileSpill.MULTI:
                returns = np.fromfile(stream, np.uint8, echoes)
                bounds = np.fromfile(stream, np.int32, pulses + 1)
            else:
                returns = bounds = None
            yield coords, sensor, returns, bounds


def trace_tile(number, window, layers=None):
    """Trace the pulses spilled to one tile and count only its columns."""
    index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset = _CONTEXT
    start_wall, start_cpu = perf_counter(), process_time()
    _reset_peak()
    columns = _window_columns(window, layer_ranges, layers)
    destination, marker = window_files(work, number)
    pending = destination.with_suffix(".part")
    counts = np.lib.format.open_memmap(pending, mode="w+", dtype=np.uint32, shape=(columns.cells, 3))
    tracer = _walker(grid, columns, counts, True)
    spilled = read = 0
    for path in sorted((work / "spill").glob(f"w*/t{number:05d}.bin")):
        read += path.stat().st_size
        for coords, sensor, returns, bounds in _read_spill(path):
            tracer.add(coords.T, sensor.T, returns, bounds)
            spilled += len(sensor)
    traversed, missing = map(int, tracer.stats)
    del tracer
    counts.flush()
    del counts
    with pending.open("rb") as stream:
        os.fsync(stream.fileno())
    pending.replace(destination)
    data = dict(window=number + 1, spilled_pulses=spilled, spill_bytes_read=read,
                traversed_pulses=traversed, missing_returns=missing,
                grid_shape=window.shape, grid_voxels=math.prod(window.shape), count_voxels=columns.cells,
                wall_seconds=perf_counter() - start_wall, cpu_seconds=process_time() - start_cpu,
                peak_rss_bytes=_proc_rss('self', 'VmHWM') or _rss(), bytes_written=destination.stat().st_blocks * 512)
    atomic_json(marker, data)
    return data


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


def init_worker(index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset=None, collinear=False,
                cleanup=False, walk=None):
    """``walk``: (full grid, z offset of ``grid`` in it). Rays step on the uncropped grid, as OccPy steps on its
    whole plot, so voxel faces and ties do not depend on the vertical crop; counts stay in ``grid``'s layers."""
    global _CONTEXT, _COLLINEAR, _CLEANUP, _WALK
    _CONTEXT = index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset
    _COLLINEAR, _CLEANUP, _WALK = collinear, cleanup, walk


_COLLINEAR = False
_CLEANUP = False
_WALK = None


def _window_columns(window, layer_ranges, layers):
    """Columns of a window, from its own layer slice when the job carries one (workers then hold no whole-grid
    arrays) or from the worker context."""
    if layers is None:
        return Columns.from_bounds(window.bounds, *layer_ranges)
    xs, ys, zs = window.bounds
    local = Columns.from_bounds((slice(0, xs.stop - xs.start), slice(0, ys.stop - ys.start), zs), *layers)
    return Columns(np.array([xs.start, ys.start, xs.stop, ys.stop], np.int32), local.first, local.offsets)


def window_layers(window, layer_ranges):
    xs, ys, _ = window.bounds
    return tuple(np.ascontiguousarray(part[xs, ys]) for part in layer_ranges)


def _walker(grid, columns, counts, owned):
    if _WALK is None:
        return Walker(grid, columns, counts, owned=owned)
    full, offset = _WALK
    shifted = Columns(columns.rectangle, np.ascontiguousarray(columns.first + offset, dtype=np.int32), columns.offsets)
    return Walker(full, shifted, counts, owned=owned)


def trace_window(number, window, layers=None):
    index, grid, time, xyz, work, single_files, layer_ranges, coverage, pathset = _CONTEXT
    start_wall, start_cpu = perf_counter(), process_time()
    _reset_peak()
    columns = _window_columns(window, layer_ranges, layers)
    destination, marker = window_files(work, number)
    pending = destination.with_suffix(".part")
    counts = np.lib.format.open_memmap(pending, mode="w+", dtype=np.uint32, shape=(columns.cells, 3))
    tracer = _walker(grid, columns, counts, window.owned)
    fed = _feed(window, tracer, index, grid, time, xyz, single_files, coverage, pathset)
    traversed, missing = map(int, tracer.stats)
    del tracer
    counts.flush()
    del counts
    with pending.open("rb") as stream:
        os.fsync(stream.fileno())
    pending.replace(destination)
    data = dict(window=number + 1, gps_from=window.lower, gps_until=window.upper, **fed,
                traversed_pulses=traversed, missing_returns=missing,
                grid_shape=window.shape, grid_voxels=math.prod(window.shape), count_voxels=columns.cells,
                wall_seconds=perf_counter() - start_wall, cpu_seconds=process_time() - start_cpu,
                peak_rss_bytes=_proc_rss('self', 'VmHWM') or _rss(), bytes_written=destination.stat().st_blocks * 512)
    if pathset is None:
        data.pop("unassigned_echoes")
    atomic_json(marker, data)
    return data


def _reset_peak():
    try:
        Path("/proc/self/clear_refs").write_text("5", encoding="ascii")
    except OSError:
        pass


def _feed(window, tracer, index, grid, time, xyz, single_files, coverage, pathset):
    """Pair the window's echoes into pulses and pass them to ``tracer.add`` (a Walker or a tile spill)."""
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
                coords = [axis[single] * scale + offset for axis, scale, offset in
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
                if _CLEANUP and not complete.all():
                    batch, sizes, complete = cleanup_incomplete(batch, sizes, complete)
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
    return dict(points_read=decoded, echoes_traced=traced, recovered_echoes=recovered, unpaired_echoes=unpaired,
                unassigned_echoes=unassigned)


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
    points = [records[axis] * scale + offset
              for axis, scale, offset in zip(("x", "y", "z"), scales, offsets)]
    pulses = np.r_[0, np.cumsum(sizes, dtype=np.int32)].astype(np.int32, copy=False)
    rn = records["returns"] & 15
    seconds = records["time"][pulses[:-1]]
    sensors = _positions(seconds, time, xyz) if pathset is None else pathset.positions(seconds, which)
    if _COLLINEAR:
        sensors = collinear_sensors(points, tuple(sensors), rn, sizes)
    tracer.add(points, sensors, rn, pulses)
    return int(sizes.sum()), skipped


def cleanup_incomplete(batch, sizes, complete):
    """OccPy's cleanup_incomplete_pulses (Pulse::cleanupPulse, OccPy 0.3.0, MIT, Daniel Kukenbrink): renumber an
    incomplete pulse's echoes 1..k in return-number order (a repeated return number keeps its first echo) and
    declare k returns. ``batch`` is ordered by time, source, channel and return number, as _sorted_fragments
    yields it."""
    group = np.repeat(np.arange(len(sizes)), sizes)
    rn = batch["returns"] & 15
    repeated = np.r_[False, (group[1:] == group[:-1]) & (rn[1:] == rn[:-1])] & ~complete[group]
    batch, group = batch[~repeated], group[~repeated]
    sizes = np.bincount(group, minlength=len(sizes))
    starts = np.cumsum(sizes) - sizes
    rank = (np.arange(len(batch)) - np.repeat(starts, sizes) + 1).astype(np.uint8)
    fixed = ~complete[group]
    batch = batch.copy()
    batch["returns"][fixed] = rank[fixed] | (sizes[group[fixed]].astype(np.uint8) << 4)
    keep = sizes > 0
    return batch, sizes[keep], np.ones(int(keep.sum()), bool)


def collinear_sensors(points, sensors, rn, sizes):
    """OccPy's Pulse::moveSensorPosToLine (OccPy 0.3.0, MIT, Daniel Kukenbrink): project each pulse's sensor
    position onto the line through its first and last return, in OccPy's order of operations. A pulse whose first
    and last return coincide keeps its position (OccPy would divide by zero)."""
    pulse = np.repeat(np.arange(len(sizes)), sizes)
    first = np.empty(len(sizes), np.int64)
    last = np.empty(len(sizes), np.int64)
    first[pulse[rn == 1]] = np.flatnonzero(rn == 1)
    is_last = rn == sizes[pulse]
    last[pulse[is_last]] = np.flatnonzero(is_last)
    e1 = [axis[first] for axis in points]
    direction = [axis[last] - start for axis, start in zip(points, e1)]
    dot = 0.0
    magnitude = 0.0
    for sensor, start, step in zip(sensors, e1, direction):
        dot = dot + (sensor - start) * step
    for step in direction:
        magnitude = magnitude + step * step
    with np.errstate(divide="ignore", invalid="ignore"):
        t = dot / magnitude
    keep = magnitude > 0
    return tuple(np.where(keep, start + t * step, sensor) for sensor, start, step in zip(sensors, e1, direction))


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
