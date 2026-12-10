"""OccPy's remaining outputs on the traced counts: the voxel grids, hit-derived terrain and surface rasters, the
height-normalised grids, PLY voxel meshes and the transect, profile and terrain figures.

Ported from OccPy 0.3.0 (Kuekenbrink et al. 2017; MIT, Daniel Kuekenbrink, https://github.com/dkueken/OccPy):
``OccPy.save_raytracing_output``, ``terrainmodel.nhit_to_dtm`` / ``nhit_to_dsm``,
``util.normalize_occlusion_grids``, ``util.prepare_ply`` and ``visualization.plot_transect`` /
``plot_profile`` / ``plot_terrain_models``. The arrays equal OccPy's for the same grid; they are built in
column slabs from the stored counts so memory stays bounded, and written as ``.npy`` members of a zip (``.npz``).
"""
from __future__ import annotations

import math
import os
import shutil
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

GIB = 2**30
NODATA_VALUE = -9999.0  # OccPy terrainmodel.NODATA_VALUE
SLAB_BYTES = 512 * 2**20  # counts held per column slab while exporting
RAW_BYTES_PER_VOXEL = 13  # Nhit, Nmiss, Nocc as int32 and Classification as uint8
NORM_BYTES_PER_VOXEL = 32  # the four normalised grids as int64 (OccPy's dtype=int)
PLY_BYTES_PER_VOXEL = 8 * 32 + 12 * 13  # 8 float64 X, Y, Z, data vertices and 12 uchar + 3 int32 faces


class ExportTooLarge(ValueError):
    """An OccPy grid export exceeds its size limit."""


@dataclass
class Exports:
    """Optional OccPy outputs. Paths are final destinations; ``None`` leaves an output out."""
    grids: Path | None = None  # Nhit, Nmiss, Nocc, Classification (.npz)
    normalized: Path | None = None  # Nhit_norm, Nmiss_norm, Nocc_norm, Classification_norm, chm, OcclFrac2D (.npz)
    dtm_out: Path | None = None  # nhit_to_dtm GeoTIFF
    dsm_out: Path | None = None  # nhit_to_dsm GeoTIFF
    ply: Path | None = None  # zip of PLY voxel meshes
    transect_png: Path | None = None
    profile_png: Path | None = None
    terrain_png: Path | None = None
    dtm_sigma: float | None = None
    dsm_sigma: float | None = None
    norm_ground: str = "auto"  # dtm (the --dtm raster), hits (nhit_to_dtm) or auto (dtm when given, else hits)
    norm_top: str = "auto"  # dsm (the --dsm raster), hits (nhit_to_dsm), last_hit (no DSM) or auto (dsm when given)
    lower_threshold: float = 0.0
    transect: dict = field(default_factory=dict)  # plot_transect keywords
    profile: dict = field(default_factory=dict)  # plot_profile keywords
    max_bytes: int = 8 * GIB

    def destinations(self) -> tuple[Path, ...]:
        return tuple(p for p in (self.grids, self.normalized, self.dtm_out, self.dsm_out, self.ply, self.transect_png,
                                 self.profile_png, self.terrain_png) if p is not None)

    @property
    def active(self) -> bool:
        return bool(self.destinations())

    @property
    def needs_normalized(self) -> bool:
        return any(p is not None for p in (self.normalized, self.transect_png, self.profile_png))

    @property
    def needs_hit_surfaces(self) -> bool:
        return (self.dtm_out is not None or self.dsm_out is not None or self.terrain_png is not None
                or (self.needs_normalized and ("hits" in (self.norm_ground, self.norm_top))))


def plot_dim(grid) -> list[float]:
    """OccPy's plot_dim of a grid: [minX, minY, minZ, maxX, maxY, maxZ]."""
    low = [float(v) for v in grid.origin]
    return low + [float(grid.origin[i] + grid.shape[i] * grid.voxel) for i in range(3)]


def estimate_bytes(shape, exports: Exports) -> int:
    """Uncompressed bytes of the grid exports before tracing (PLY is counted exactly again once traced)."""
    voxels = math.prod(shape)
    total = RAW_BYTES_PER_VOXEL * voxels  # the raw grids back every export
    if exports.needs_normalized:
        total += NORM_BYTES_PER_VOXEL * voxels
    return total


def precheck(shape, exports: Exports) -> None:
    """Refuse before tracing: the grids, and the PLY meshes, whose Classification mesh alone holds every voxel."""
    check_size(estimate_bytes(shape, exports), exports, "The OccPy grid exports")
    if exports.ply is not None:
        check_size(PLY_BYTES_PER_VOXEL * math.prod(shape), exports, "The PLY voxel meshes")


def check_size(needed: int, exports: Exports, what: str) -> None:
    if needed > exports.max_bytes:
        raise ExportTooLarge(f"{what} need about {needed / GIB:.1f} GiB uncompressed, above the "
                             f"{exports.max_bytes / GIB:g} GiB limit (--occlusion-export-max-gib); restrict "
                             "--occlusion-extent, increase --voxel or raise the limit.")


def resolve_sources(exports: Exports, dtm: Path | None, dsm: Path | None) -> tuple[str, str]:
    ground = exports.norm_ground
    if ground == "auto":
        ground = "dtm" if dtm is not None else "hits"
    if ground == "dtm" and dtm is None:
        raise ValueError("--occlusion-normalize-ground dtm requires --dtm.")
    top = exports.norm_top
    if top == "auto":
        top = "dsm" if dsm is not None else "last_hit"
    if top == "dsm" and dsm is None:
        raise ValueError("--occlusion-normalize-top dsm requires --dsm.")
    return ground, top


# ---------------------------------------------------------------------------------------------------------------
# Rasters as OccPy reads and writes them
# ---------------------------------------------------------------------------------------------------------------

def read_occpy_raster(path: Path, dim: list[float], vox_dim: float, nx: int, ny: int) -> np.ndarray:
    """A DTM or DSM as OccPy's normalize_occlusion_grids reads it: crop to the grid extent and read bilinearly at
    the voxel size when pixel size or extent differ (TerrainModel.crop2extent), flip to south-up and fill nodata
    (rasterio fillnodata). Returns the raster's own dtype, indexed [y, x] from the south, as OccPy uses it."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.fill import fillnodata
    from rasterio.io import MemoryFile
    from rasterio.windows import from_bounds

    min_x, min_y, max_x, max_y = dim[0], dim[1], dim[3], dim[4]
    target = (min_x, max_y, max_x, min_y)

    def crop(dataset, memory):
        window = from_bounds(min_x, min_y, max_x, max_y, dataset.transform)
        data = dataset.read(1, window=window)[np.newaxis]
        profile = dataset.profile.copy()
        profile.update(height=data.shape[-2], width=data.shape[-1], transform=dataset.window_transform(window),
                       count=data.shape[0])
        with memory.open(**profile) as cropped:
            cropped.write(data)
        cropped = memory.open()
        scale_x, scale_y = cropped.res[0] / vox_dim, cropped.res[1] / vox_dim
        data = cropped.read(out_shape=(cropped.count, int(cropped.height * scale_y), int(cropped.width * scale_x)),
                            resampling=Resampling.bilinear)
        profile = cropped.profile.copy()
        profile.update(height=data.shape[-2], width=data.shape[-1],
                       transform=cropped.transform * cropped.transform.scale(1 / scale_x, 1 / scale_y))
        resampled = MemoryFile()
        with resampled.open(**profile) as out:
            out.write(data)
        return resampled, resampled.open()

    files = []
    try:
        dataset = rasterio.open(path)
        files.append(dataset)
        if dataset.res[0] != vox_dim:
            memory = MemoryFile()
            files.append(memory)
            memory, dataset = crop(dataset, memory)
            files += [memory, dataset]
        bounds = dataset.bounds
        if (bounds.left, bounds.top, bounds.right, bounds.bottom) != target:
            memory = MemoryFile()
            files.append(memory)
            memory, dataset = crop(dataset, memory)
            files += [memory, dataset]
        nodata = dataset.nodatavals[0]
        data = np.flipud(dataset.read(1))
        data = fillnodata(data, mask=data != nodata)
    finally:
        for handle in reversed(files):
            handle.close()
    if data.shape != (ny, nx):
        from .occlusion import TerrainError

        raise TerrainError(f"{Path(path).name} does not cover the occlusion grid ({nx} x {ny} columns) at {vox_dim} m.")
    return np.ascontiguousarray(data)


def elevation_from_hits(index: np.ndarray, dim: list[float], vox_dim: float) -> np.ndarray:
    """OccPy terrainmodel._elevation_from_nhit_grid from the lowest or highest hit layer of each column (-1: none):
    the voxel-centre height, NODATA_VALUE without hits, north-up (ny, nx)."""
    elevation = dim[2] + (index.astype(np.float64) + 0.5) * vox_dim
    elevation = np.where(index >= 0, elevation, NODATA_VALUE)
    return np.flipud(elevation.T)


def smooth_elevation(elevation: np.ndarray, sigma) -> np.ndarray:
    """OccPy terrainmodel._smooth_elevation: nodata-aware Gaussian smoothing (normalised convolution)."""
    from scipy.ndimage import gaussian_filter

    if not sigma:
        return elevation
    valid = elevation != NODATA_VALUE
    if not np.any(valid):
        return elevation
    data = np.where(valid, elevation, 0.0)
    weights = valid.astype(np.float64)
    data_smooth = gaussian_filter(data, sigma=sigma)
    weight_smooth = gaussian_filter(weights, sigma=sigma)
    smoothed = elevation.copy()
    smoothed[valid] = data_smooth[valid] / weight_smooth[valid]
    return smoothed


def write_elevation(elevation: np.ndarray, dim: list[float], vox_dim: float, out_file: Path, crs=None) -> None:
    """OccPy terrainmodel._write_elevation_geotiff: a single-band float32 GeoTIFF with nodata -9999."""
    import rasterio
    from rasterio.transform import from_origin

    with rasterio.open(out_file, "w", driver="GTiff", height=elevation.shape[0], width=elevation.shape[1],
                       count=1, dtype="float32", crs=crs, transform=from_origin(dim[0], dim[4], vox_dim, vox_dim),
                       nodata=NODATA_VALUE) as dst:
        dst.write(elevation.astype("float32"), 1)


# ---------------------------------------------------------------------------------------------------------------
# Grids
# ---------------------------------------------------------------------------------------------------------------

def _slabs(nx, bytes_per_column):
    step = max(1, min(nx, SLAB_BYTES // max(1, bytes_per_column)))
    for start in range(0, nx, step):
        yield slice(start, min(nx, start + step))


def _python_slice(start: np.ndarray, stop: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Start and length of ``array[start:stop]`` on an axis of length n, Python slice semantics included
    (negative bounds count from the end, both are clipped)."""
    start = np.where(start < 0, np.maximum(start + n, 0), np.minimum(start, n))
    stop = np.where(stop < 0, np.maximum(stop + n, 0), np.minimum(stop, n))
    return start, np.maximum(stop - start, 0)


def _gather(source: np.ndarray, start: np.ndarray, length: np.ndarray, depth: int, dtype) -> np.ndarray:
    """out[x, y, k] = source[x, y, start + k] for k < length, else 0."""
    k = np.arange(depth)
    index = start[:, :, None] + k
    keep = k < length[:, :, None]
    index = np.where(keep, index, 0)
    if source.shape[2] == 0:
        return np.zeros((*start.shape, depth), dtype)
    index = np.minimum(index, source.shape[2] - 1)
    out = np.take_along_axis(np.asarray(source), index, axis=2).astype(dtype)
    out[~keep] = 0
    return out


class GridStore:
    """OccPy's raw grids (save_raytracing_output) as .npy memory maps on scratch."""

    def __init__(self, folder: Path, shape):
        self.folder, self.shape = folder, tuple(shape)
        self.arrays = {}
        for name, dtype in (("Nhit", np.int32), ("Nmiss", np.int32), ("Nocc", np.int32), ("Classification", np.uint8)):
            self.arrays[name] = np.lib.format.open_memmap(folder / f"{name}.npy", mode="w+", dtype=dtype,
                                                          shape=self.shape)
        self.low = np.full(self.shape[:2], -1, np.int64)  # lowest layer with a hit per column
        self.high = np.full(self.shape[:2], -1, np.int64)  # highest layer with a hit per column

    def fill(self, read_counts) -> None:
        nx, ny, nz = self.shape
        for xs in _slabs(nx, ny * nz * 40):
            nhit, nmiss, nocc = read_counts((xs, slice(0, ny), slice(0, nz)))
            if max(int(nhit.max(initial=0)), int(nmiss.max(initial=0)), int(nocc.max(initial=0))) > np.iinfo(np.int32).max:
                raise ValueError("Too many pulses traversed a voxel for OccPy's 32-bit grids.")
            self.arrays["Nhit"][xs] = nhit
            self.arrays["Nmiss"][xs] = nmiss
            self.arrays["Nocc"][xs] = nocc
            classes = np.zeros(nhit.shape, np.uint8)
            # OccPy save_raytracing_output, in its order.
            classes[(nhit > 0)] = 1
            classes[(nhit == 0) & (nmiss > 0)] = 2
            classes[(nhit == 0) & (nmiss == 0) & (nocc > 0)] = 3
            classes[(nhit == 0) & (nmiss == 0) & (nocc == 0)] = 4
            self.arrays["Classification"][xs] = classes
            hits = nhit > 0
            has = hits.any(axis=2)
            self.low[xs] = np.where(has, hits.argmax(axis=2), -1)
            self.high[xs] = np.where(has, nz - 1 - hits[:, :, ::-1].argmax(axis=2), -1)
            del nhit, nmiss, nocc, classes, hits
        for array in self.arrays.values():
            array.flush()


def normalize(store: GridStore, dtm: np.ndarray, dsm: np.ndarray | None, dim: list[float], vox_dim: float,
              lower_threshold: float, folder: Path) -> dict:
    """OccPy util.normalize_occlusion_grids, vectorised per column slab. ``dtm`` and ``dsm`` are read as OccPy
    reads them ([y, x] south-up, own dtype). Returns the normalised arrays as .npy memory maps and OcclFrac2D."""
    nx, ny, nz = store.shape
    nhit = store.arrays["Nhit"]
    classes = store.arrays["Classification"]
    skip = int(np.ceil(lower_threshold / vox_dim))
    zind_dtm = np.floor((dtm - dim[2]) / vox_dim).astype(np.int64).T  # [x, y], in the raster's dtype as OccPy
    if dsm is not None:
        zind_dsm = np.floor((dsm - dim[2]) / vox_dim).astype(np.int64).T
        chm = dsm - dtm
        depth = int(np.ceil(np.amax(chm) / vox_dim))
        if depth < 0:
            raise ValueError("The DSM lies below the DTM everywhere; OccPy cannot size the normalised grids.")
    else:
        zind_dsm = np.where(store.high >= 0, store.high, -1)  # util.last_nonzero(nhit, axis) per column
        chm = ((zind_dsm - zind_dtm) * vox_dim).T.astype(np.float64)
        depth = None
    start, length = _python_slice(zind_dtm, zind_dsm, nz)
    if depth is None:
        depth = int(length.max(initial=0))
    elif int(length.max(initial=0)) > depth:
        raise ValueError("A DTM-to-DSM column is longer than OccPy's normalised grid height (ceil(max CHM / voxel)).")
    buf_start, buf_length = _python_slice(zind_dtm + skip, zind_dsm, nz)
    out = {}
    for name in ("Nhit_norm", "Nmiss_norm", "Nocc_norm", "Classification_norm"):
        out[name] = np.lib.format.open_memmap(folder / f"{name}.npy", mode="w+", dtype=np.int64, shape=(nx, ny, depth))
    occl = np.zeros((nx, ny), np.float64)
    sources = (("Nhit_norm", nhit), ("Nmiss_norm", store.arrays["Nmiss"]), ("Nocc_norm", store.arrays["Nocc"]),
               ("Classification_norm", classes))
    for xs in _slabs(nx, ny * max(nz, depth) * 48):
        for name, source in sources:
            out[name][xs] = _gather(source[xs], start[xs], length[xs], depth, np.int64)
        buffer = _gather(classes[xs], buf_start[xs], buf_length[xs], int(buf_length.max(initial=0)), np.int64)
        hidden = (buffer == 3).sum(axis=2)
        n = buf_length[xs]
        occl[xs] = np.where(n > 0, hidden / np.maximum(n, 1), 0)
    for array in out.values():
        array.flush()
    out["chm"] = chm
    out["OcclFrac2D"] = occl
    return out


def write_npz(path: Path, members: dict) -> None:
    """A .npz (zip of .npy) from .npy files or arrays, streamed and deflated."""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as archive:
        for name, value in members.items():
            if isinstance(value, np.memmap):
                archive.write(value.filename, f"{name}.npy")
            else:
                with archive.open(f"{name}.npy", "w", force_zip64=True) as stream:
                    np.lib.format.write_array(stream, np.asarray(value), allow_pickle=False)


# ---------------------------------------------------------------------------------------------------------------
# PLY (util.prepare_ply + OSToolBox.write_ply)
# ---------------------------------------------------------------------------------------------------------------

_FACES = np.array([[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4],
                   [2, 3, 7], [2, 7, 6], [1, 2, 6], [1, 6, 5], [3, 0, 4], [3, 4, 7]], np.int64)


def _corner_offsets(vox_dim):
    o = vox_dim / 2.
    return np.array([[-o, -o, -o], [o, -o, -o], [o, o, -o], [-o, o, -o],
                     [-o, -o, o], [o, -o, o], [o, o, o], [-o, o, o]])


def write_ply(path: Path, data: np.ndarray, origin, vox_dim: float) -> int:
    """One PLY mesh as OccPy writes it (binary, X, Y, Z, data float64 vertices and triangle faces, 8 corners and
    12 triangles per voxel with a value above 0). Voxels sit at their own centres; see docs/occlusion.md for the
    two placement problems of OccPy's array_3d_to_2d this avoids. Returns the voxel count."""
    import sys

    nx, ny, nz = data.shape
    count = 0
    for xs in _slabs(nx, ny * nz * 8):
        count += int(np.count_nonzero(np.asarray(data[xs]) > 0))
    if count * 8 > np.iinfo(np.int32).max:
        raise ExportTooLarge("The PLY mesh needs more vertices than its 32-bit face indices hold.")
    corners = _corner_offsets(vox_dim)
    with open(path, "w") as stream:
        header = ["ply", f"format binary_{sys.byteorder}_endian 1.0", f"element vertex {count * 8:d}",
                  "property float64 X", "property float64 Y", "property float64 Z", "property float64 data",
                  f"element face {count * 12:d}", "property list uchar int vertex_indices", "end_header"]
        stream.write("".join(f"{line}\n" for line in header))
    vertex_type = np.dtype([("X", "<f8"), ("Y", "<f8"), ("Z", "<f8"), ("data", "<f8")])
    face_type = np.dtype([("k", "u1"), ("0", "<i4"), ("1", "<i4"), ("2", "<i4")])
    with open(path, "ab") as stream:
        for xs in _slabs(nx, ny * nz * 8):
            block = np.asarray(data[xs])
            ix, iy, iz = np.nonzero(block > 0)
            if not len(ix):
                continue
            centres = np.column_stack((origin[0] + (ix + xs.start + 0.5) * vox_dim,
                                       origin[1] + (iy + 0.5) * vox_dim,
                                       origin[2] + (iz + 0.5) * vox_dim))
            xyz = (centres[:, None, :] + corners).reshape(-1, 3)
            vertices = np.empty(len(xyz), vertex_type)
            vertices["X"], vertices["Y"], vertices["Z"] = xyz[:, 0], xyz[:, 1], xyz[:, 2]
            vertices["data"] = np.repeat(block[ix, iy, iz].astype(np.float64), 8)
            vertices.tofile(stream)
        done = 0
        while done < count:
            n = min(count - done, 1 << 20)
            faces = (_FACES[None, :, :] + 8 * np.arange(done, done + n)[:, None, None]).reshape(-1, 3)
            records = np.empty(len(faces), face_type)
            records["k"] = 3
            records["0"], records["1"], records["2"] = faces[:, 0], faces[:, 1], faces[:, 2]
            records.tofile(stream)
            done += n
    return count


def write_ply_zip(path: Path, meshes: dict, work: Path) -> dict:
    counts = {}
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as archive:
        for name, (data, origin, vox_dim) in meshes.items():
            ply = work / f"{name}.ply"
            counts[name] = write_ply(ply, data, origin, vox_dim)
            archive.write(ply, f"{name}.ply")
            ply.unlink()
    return counts


# ---------------------------------------------------------------------------------------------------------------
# Figures (visualization.py), Agg backend, no display
# ---------------------------------------------------------------------------------------------------------------

_BASE_FIG_PROP = dict(label_size=8, label_size_ticks=6, label_size_tiny=4, out_format="png")
TRANSECT_FIG_PROP = dict(_BASE_FIG_PROP, fig_size=(3.14, 2.25))
PROFILE_FIG_PROP = dict(_BASE_FIG_PROP, fig_size=(1.75, 3.2))
TERRAIN_FIG_PROP = dict(_BASE_FIG_PROP, fig_size=(9, 3))
# seaborn.color_palette("colorblind", 3), which OccPy's plot_profile uses (seaborn is not in the image).
_COLORBLIND = [(0.00392156862745098, 0.45098039215686275, 0.6980392156862745),
               (0.8705882352941177, 0.5607843137254902, 0.0196078431372549),
               (0.00784313725490196, 0.6196078431372549, 0.45098039215686275)]


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def transect_slices(Nhit, Classification, OcclFrac=None, mode="binary", start_ind=None, end_ind=None, axis=0,
                    chm=None):
    """The arrays OccPy's plot_transect draws (before rot90): hit sum, occluded share, and the CHM line."""
    binary = mode == "binary"
    if start_ind is None:
        start_ind = 0
    if end_ind is None:
        end_ind = Nhit.shape[axis]
    chm_slice = None
    if axis == 0:
        nhit = np.sum(Nhit[start_ind:end_ind, :, :], axis=axis)
        occl = np.sum(Classification[start_ind:end_ind, :, :] == 3, axis=axis) / (end_ind - start_ind)
        if chm is not None:
            chm_slice = np.max(chm[:, start_ind:end_ind], axis=1)
    elif axis == 1:
        nhit = np.sum(Nhit[:, start_ind:end_ind, :], axis=axis)
        if binary:
            occl = np.sum(Classification[:, start_ind:end_ind, :] == 3, axis=axis) / (end_ind - start_ind)
        else:
            sub = OcclFrac[:, start_ind:end_ind, :]
            mask = sub >= 0.8
            sums = np.sum(np.where(mask, sub, 0), axis=axis)
            counts = np.sum(mask, axis=axis)
            with np.errstate(divide="ignore", invalid="ignore"):
                occl = np.divide(sums, counts)
                occl[counts == 0] = 0
        if chm is not None:
            chm_slice = np.max(chm[start_ind:end_ind, :], axis=0)
    else:
        nhit = np.sum(Nhit[:, :, start_ind:end_ind], axis=axis)
        occl = np.sum(Classification[:, :, start_ind:end_ind] == 3, axis=axis) / (end_ind - start_ind)
    return nhit, occl, chm_slice, start_ind, end_ind


def plot_transect(Nhit, Classification, dim, vox_dim, out_file, mode="binary", OcclFrac=None, start_ind=None,
                  end_ind=None, axis=0, chm=None, vertBuffer=0, nhit_max=100000, nhit_min=1):
    """OccPy visualization.plot_transect, written to ``out_file``."""
    from matplotlib.colors import LogNorm

    plt = _pyplot()
    if mode not in ("binary", "fraction"):
        raise ValueError(f"mode must be 'binary' or 'fraction', got {mode!r}.")
    binary = mode == "binary"
    if not binary and axis == 1 and OcclFrac is None:
        raise ValueError("mode='fraction' with axis=1 requires the OcclFrac grid.")
    fig_prop = TRANSECT_FIG_PROP
    nhit, occl, chm_slice_ref, start_ind, end_ind = transect_slices(Nhit, Classification, OcclFrac, mode, start_ind,
                                                                    end_ind, axis, chm)
    grid_dim = (int((dim[3] - dim[0]) / vox_dim), int((dim[4] - dim[1]) / vox_dim), int((dim[5] - dim[2]) / vox_dim))
    OcclFrac_Slice = np.rot90(occl)
    NHit_Slice = np.rot90(nhit)
    fig = plt.figure(figsize=fig_prop["fig_size"])
    ax = fig.add_subplot(1, 1, 1)
    x_axis_vect = None
    if axis in (0, 1):
        a = 1 if axis == 0 else 0
        ax.set_xlabel("Y [m]" if axis == 0 else "X [m]", fontsize=fig_prop["label_size"])
        ax.set_ylabel("Height a.g. [m]", fontsize=fig_prop["label_size"])
        extent = [dim[a] - dim[a], dim[a + 3] - dim[a], 0, OcclFrac_Slice.shape[0] * vox_dim]
        if vertBuffer != 0:
            extent_buf = extent.copy()
            extent_buf[3] = extent_buf[3] + vertBuffer
            ax.axis(extent_buf)
        else:
            ax.axis(extent)
        x_axis_vect = np.linspace(start=dim[a] - dim[a], stop=dim[a + 3] - dim[a], num=grid_dim[a])
    else:
        ax.set_xlabel("X [m]", fontsize=fig_prop["label_size"])
        ax.set_ylabel("Y [m]", fontsize=fig_prop["label_size"])
        extent = [dim[0] - dim[0], dim[3] - dim[0], dim[1] - dim[1], dim[4] - dim[1]]
        ax.axis(extent)
    plt.yticks(fontsize=fig_prop["label_size_ticks"])
    plt.xticks(fontsize=fig_prop["label_size_ticks"])
    reds_cmap = plt.get_cmap(name="plasma_r" if binary else "inferno_r").copy()
    reds_cmap.set_under("k", alpha=0)
    grey_cmap = plt.get_cmap(name="Grays_r").copy()
    grey_cmap.set_under("k", alpha=0)
    if binary:
        hit_vmin, hit_vmax = nhit_min, nhit_max
        occl_vmin, occl_vmax = 1, 50
    else:
        hit_vmin, hit_vmax = 1, np.amax(NHit_Slice)
        occl_vmin, occl_vmax = np.percentile(OcclFrac_Slice * 100, [50, 99])
    im1 = ax.imshow(NHit_Slice, cmap=grey_cmap, norm=LogNorm(vmin=hit_vmin, vmax=hit_vmax), interpolation="none",
                    extent=extent, alpha=1, aspect="auto")
    im2 = ax.imshow(OcclFrac_Slice * 100, cmap=reds_cmap, vmin=occl_vmin, vmax=occl_vmax, interpolation="none",
                    alpha=0.75, aspect="auto", extent=extent)
    n_slots, slot_width, margin = 3, 0.28, 0.05
    gap = (1 - 2 * margin - n_slots * slot_width) / (n_slots - 1)
    slot_height, y_pos_axes = 0.05, 0.98
    if x_axis_vect is not None and chm is not None:
        chm_ref_plot = ax.plot(x_axis_vect, chm_slice_ref, label="ULS CHM")
        legend_ax = ax.inset_axes([slot_width + gap + margin, y_pos_axes, slot_width, slot_height])
        legend_ax.axis("off")
        legend = legend_ax.legend(handles=[chm_ref_plot[0]], loc="center", frameon=True, ncol=1,
                                  fontsize=fig_prop["label_size_ticks"])
        legend.get_frame().set_alpha(1)
    cax1 = ax.inset_axes([margin, y_pos_axes, slot_width, slot_height])
    cb1 = plt.colorbar(im1, cax=cax1, orientation="horizontal")
    cb1.ax.tick_params(labelsize=fig_prop["label_size_tiny"])
    cb1.set_label("Nr. Hits", size=fig_prop["label_size_ticks"])
    ticks = [10, 100, 1000]
    cb1.set_ticks(ticks)
    cb1.set_ticklabels([str(t) for t in ticks])
    cax2 = ax.inset_axes([2 * (slot_width + gap) + margin, y_pos_axes, slot_width, slot_height])
    cb2 = plt.colorbar(im2, cax=cax2, orientation="horizontal")
    cb2.set_label("Occlusion [%]", size=fig_prop["label_size_ticks"])
    cb2.ax.tick_params(labelsize=fig_prop["label_size_tiny"])
    plt.tight_layout()
    plt.savefig(out_file, dpi=300, format="png")
    plt.close()


def profile_values(Classification, dim, vox_dim, low_thresh=0):
    """Heights and the filled, occluded and empty percentages OccPy's plot_profile stacks."""
    grid_dim = (int((dim[3] - dim[0]) / vox_dim), int((dim[4] - dim[1]) / vox_dim), int((dim[5] - dim[2]) / vox_dim))
    vert_vect = np.arange(start=low_thresh, stop=Classification.shape[2] * vox_dim, step=vox_dim)
    Classification = Classification[:, :, int(low_thresh / vox_dim):]
    area = grid_dim[0] * grid_dim[1]
    occl = np.sum(np.sum(Classification == 3, axis=0), axis=0) / area
    filled = np.sum(np.sum(Classification == 1, axis=0), axis=0) / area
    empty = np.sum(np.sum(np.logical_or(Classification == 2, Classification == 0), axis=0), axis=0) / area
    heights = vert_vect[0:len(occl)]
    return heights, np.column_stack([filled * 100, occl * 100, empty * 100])


def _darken(color, amount=0.6):
    from matplotlib.colors import to_rgb

    r, g, b = to_rgb(color)
    return r * amount, g * amount, b * amount


def plot_profile(Classification, dim, vox_dim, out_file, low_thresh=0, vertBuffer=0, max_percentage=100):
    """OccPy visualization.plot_profile, written to ``out_file``."""
    plt = _pyplot()
    fig_prop = PROFILE_FIG_PROP
    heights, percentages = profile_values(Classification, dim, vox_dim, low_thresh)
    categories = ["Filled", "Occluded", "Empty"]
    cumulative = np.cumsum(percentages, axis=1)
    palette = list(_COLORBLIND)
    palette[2] = (1.0, 1.0, 1.0)
    fig, ax = plt.subplots(figsize=fig_prop["fig_size"])
    for i, _ in enumerate(categories):
        left = cumulative[:, i - 1] if i > 0 else np.zeros_like(heights)
        ax.fill_betweenx(heights, left, cumulative[:, i], color=palette[i], alpha=0.6)
        ax.plot(cumulative[:, i], heights, color=_darken(palette[i], 0.8), linewidth=1.5, label="_nolegend_")
    ax.set_xlabel("Percentage of voxels [%]", fontsize=fig_prop["label_size"])
    ax.set_ylabel("Height above ground [m]", fontsize=fig_prop["label_size"])
    ax.set_xlim(0.1, max_percentage)
    ax.set_ylim(0, np.max(heights) + vertBuffer)
    plt.xticks(fontsize=fig_prop["label_size_ticks"])
    plt.yticks(fontsize=fig_prop["label_size_ticks"])
    ax.legend(categories[0:2], fontsize=fig_prop["label_size_ticks"])
    plt.tight_layout()
    plt.savefig(out_file, dpi=300, format="png")
    plt.close()


def plot_terrain_models(dtm, dsm, dim, out_file):
    """OccPy visualization.plot_terrain_models (DTM, DSM and CHM from the hits), written to ``out_file``."""
    plt = _pyplot()
    fig_prop = TERRAIN_FIG_PROP
    dtm = np.where(dtm == NODATA_VALUE, np.nan, dtm)
    dsm = np.where(dsm == NODATA_VALUE, np.nan, dsm)
    chm = dsm - dtm
    extent = [dim[0], dim[3], dim[1], dim[4]]
    fig, axes = plt.subplots(ncols=3, figsize=fig_prop["fig_size"], sharex=True, sharey=True)
    for ax, data, title, cmap in zip(axes, [dtm, dsm, chm], ["DTM", "DSM", "CHM (DSM - DTM)"],
                                     ["terrain", "terrain", "viridis"]):
        im = ax.imshow(data, cmap=cmap, extent=extent, origin="upper", aspect="equal")
        ax.set_title(title, fontsize=fig_prop["label_size"])
        ax.set_xlabel("X [m]", fontsize=fig_prop["label_size"])
        ax.tick_params(labelsize=fig_prop["label_size_ticks"])
        cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.046, pad=0.15)
        cb.ax.tick_params(labelsize=fig_prop["label_size_tiny"])
        cb.set_label("Height [m]", size=fig_prop["label_size_ticks"])
    axes[0].set_ylabel("Y [m]", fontsize=fig_prop["label_size"])
    plt.tight_layout()
    plt.savefig(out_file, dpi=300, format="png")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------------------------------------------

def write(exports: Exports, grid, read_counts, crs_wkt, work: Path, dtm: Path | None = None,
          dsm: Path | None = None) -> tuple[dict, dict]:
    """Write the requested exports into ``work``. Returns {destination: staged file} and a report section."""
    dim = plot_dim(grid)
    vox_dim = grid.voxel
    nx, ny, nz = grid.shape
    staged, report = {}, {"plot_dim": dim, "grid_shape": [nx, ny, nz]}
    store_dir = work / "occpy-grids"
    store_dir.mkdir()
    store = GridStore(store_dir, grid.shape)
    store.fill(read_counts)
    if exports.grids is not None:
        target = work / "grids.npz"
        write_npz(target, {**store.arrays, "plot_dim": np.asarray(dim), "vox_dim": np.asarray(vox_dim)})
        staged[exports.grids] = target
    hit_dtm = hit_dsm = None
    hit_files = {}
    # "auto" ground/top resolve to the hits when no DTM/DSM is given, so decide on the resolved sources.
    sources = resolve_sources(exports, dtm, dsm) if exports.needs_normalized else ()
    if exports.needs_hit_surfaces or "hits" in sources:
        hit_dtm = smooth_elevation(elevation_from_hits(store.low, dim, vox_dim), exports.dtm_sigma)
        hit_dsm = smooth_elevation(elevation_from_hits(store.high, dim, vox_dim), exports.dsm_sigma)
        for name, data, destination in (("dtm", hit_dtm, exports.dtm_out), ("dsm", hit_dsm, exports.dsm_out)):
            target = work / f"hits_{name}.tif"
            write_elevation(data, dim, vox_dim, target, crs_wkt)
            hit_files[name] = target
            if destination is not None:
                staged[destination] = target
        report["hit_surfaces"] = {"dtm_sigma": exports.dtm_sigma, "dsm_sigma": exports.dsm_sigma,
                                  "columns_without_hits": int(np.count_nonzero(store.low < 0))}
        if exports.terrain_png is not None:
            target = work / "terrain.png"
            plot_terrain_models(hit_dtm, hit_dsm, dim, target)
            staged[exports.terrain_png] = target
    normalized = None
    if exports.needs_normalized:
        ground, top = sources
        dtm_data = read_occpy_raster(hit_files["dtm"] if ground == "hits" else dtm, dim, vox_dim, nx, ny)
        dsm_data = None
        if top in ("dsm", "hits"):
            dsm_data = read_occpy_raster(hit_files["dsm"] if top == "hits" else dsm, dim, vox_dim, nx, ny)
        norm_dir = work / "occpy-normalized"
        norm_dir.mkdir()
        check_size(RAW_BYTES_PER_VOXEL * nx * ny * nz + NORM_BYTES_PER_VOXEL * nx * ny * max(1, nz), exports,
                   "The OccPy grid exports")
        normalized = normalize(store, dtm_data, dsm_data, dim, vox_dim, exports.lower_threshold, norm_dir)
        report["normalized"] = {"ground": ground, "top": top, "lower_threshold_m": exports.lower_threshold,
                                "shape": list(normalized["Nhit_norm"].shape),
                                "occluded_fraction_2d_mean": float(normalized["OcclFrac2D"].mean())}
        if exports.normalized is not None:
            target = work / "normalized.npz"
            write_npz(target, normalized)
            staged[exports.normalized] = target
        if exports.transect_png is not None:
            options = dict(exports.transect)
            fraction = None
            if options.get("mode") == "fraction":
                # The per-voxel occluded fraction (Nocc over all passes) for OccPy's fraction mode.
                hit, miss, occ = (np.asarray(normalized[k], np.float64) for k in ("Nhit_norm", "Nmiss_norm", "Nocc_norm"))
                total = hit + miss + occ
                fraction = np.divide(occ, total, out=np.zeros_like(total), where=total > 0)
            target = work / "transect.png"
            plot_transect(normalized["Nhit_norm"], normalized["Classification_norm"], dim, vox_dim, target,
                          OcclFrac=fraction, chm=normalized["chm"], **options)
            staged[exports.transect_png] = target
        if exports.profile_png is not None:
            target = work / "profile.png"
            plot_profile(normalized["Classification_norm"], dim, vox_dim, target, **exports.profile)
            staged[exports.profile_png] = target
    if exports.ply is not None:
        voxels = 0
        meshes = {name: store.arrays[name] for name in ("Nhit", "Nmiss", "Nocc", "Classification")}
        occl = np.lib.format.open_memmap(store_dir / "Occl.npy", mode="w+", dtype=np.uint8, shape=grid.shape)
        for xs in _slabs(nx, ny * nz * 2):
            block = np.asarray(store.arrays["Classification"][xs])
            occl[xs] = np.where(block == 4, block, 0)  # OccPy's "Occl.ply": the class-4 (unobserved) voxels
        meshes["Occl"] = occl
        for array in meshes.values():
            for xs in _slabs(nx, ny * nz * 8):
                voxels += int(np.count_nonzero(np.asarray(array[xs]) > 0))
        origins = {name: (grid.origin, vox_dim) for name in meshes}
        if normalized is not None:
            for name in ("Nhit_norm", "Nmiss_norm", "Nocc_norm", "Classification_norm"):
                meshes[name] = normalized[name]
                origins[name] = (np.array([grid.origin[0], grid.origin[1], 0.0]), vox_dim)
                for xs in _slabs(nx, ny * normalized[name].shape[2] * 8):
                    voxels += int(np.count_nonzero(np.asarray(normalized[name][xs]) > 0))
        check_size(voxels * PLY_BYTES_PER_VOXEL, exports, "The PLY voxel meshes")
        target = work / "voxels_ply.zip"
        counts = write_ply_zip(target, {name: (data, *origins[name]) for name, data in meshes.items()}, work)
        report["ply_voxels"] = counts
        staged[exports.ply] = target
    report["outputs"] = sorted(str(path) for path in staged)
    return staged, report


def cleanup(work: Path) -> None:
    for name in ("occpy-grids", "occpy-normalized"):
        shutil.rmtree(work / name, ignore_errors=True)
