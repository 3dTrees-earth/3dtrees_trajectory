"""OccPy's grid, terrain, normalisation, PLY, figure and return-mode outputs against inline ports of OccPy 0.3.0
(dkueken/OccPy 45b60f2, MIT, Daniel Kuekenbrink)."""
import json
import os
import zipfile
from pathlib import Path

import laspy
import numpy as np
import pytest
import rasterio

from legacy_occlusion import trace_reference
from synthetic import flight
from threedtrees_trajectory import occlusion, occpy_exports as ox, return_mode
from threedtrees_trajectory.cli import main

UNTWINE = Path(occlusion.UNTWINE)
needs_untwine = pytest.mark.skipif(not os.access(UNTWINE, os.X_OK), reason="untwine not installed")
try:
    import matplotlib  # noqa: F401
    HAS_MPL = True
except ImportError:
    HAS_MPL = False
needs_mpl = pytest.mark.skipif(not HAS_MPL, reason="matplotlib not installed")


# --- inline ports of the upstream functions --------------------------------------------------------------------

def upstream_elevation(nhit_grid, plot_dim, vox_dim, use_min):
    min_z = plot_dim[2]
    hit = nhit_grid > 0
    has_hit = np.any(hit, axis=2)
    if use_min:
        z_idx = np.argmax(hit, axis=2)
    else:
        nz = hit.shape[2]
        z_idx = nz - 1 - np.argmax(np.flip(hit, axis=2), axis=2)
    elevation = min_z + (z_idx.astype(np.float64) + 0.5) * vox_dim
    elevation = np.where(has_hit, elevation, -9999.0)
    return np.flipud(elevation.T)


def upstream_smooth(elevation, sigma):
    from scipy.ndimage import gaussian_filter

    if not sigma:
        return elevation
    valid = elevation != -9999.0
    if not np.any(valid):
        return elevation
    data = np.where(valid, elevation, 0.0)
    weights = valid.astype(np.float64)
    smoothed = elevation.copy()
    smoothed[valid] = gaussian_filter(data, sigma=sigma)[valid] / gaussian_filter(weights, sigma=sigma)[valid]
    return smoothed


def upstream_last_nonzero(arr, axis, invalid_val=-1):
    mask = arr != 0
    val = arr.shape[axis] - np.flip(mask, axis=axis).argmax(axis=axis) - 1
    return np.where(mask.any(axis=axis), val, invalid_val)


def upstream_normalize(nhit_grid, nmiss_grid, nocc_grid, classification_grid, PlotDim, vox_dim, dtm, dsm,
                       lower_threshold=0):
    """util.normalize_occlusion_grids after the rasters are read (dtm, dsm: [y, x] south-up)."""
    if dsm is not None:
        chm = dsm - dtm
        Nhit_norm = np.zeros((dtm.shape[1], dtm.shape[0], int(np.ceil(np.amax(chm) / vox_dim))), dtype=int)
        Nmiss_norm, Nocc_norm, Classification_norm = (np.zeros_like(Nhit_norm) for _ in range(3))
        OcclFrac2D = np.zeros((dtm.shape[1], dtm.shape[0]))
        for y in range(0, dsm.shape[0], 1):
            for x in range(0, dsm.shape[1], 1):
                zind_dtm = int(np.floor((dtm[y, x] - PlotDim[2]) / vox_dim))
                zind_dsm = int(np.floor((dsm[y, x] - PlotDim[2]) / vox_dim))
                prof_class = classification_grid[x, y, zind_dtm:zind_dsm]
                prof_class_buf = classification_grid[x, y, zind_dtm + int(np.ceil(lower_threshold / vox_dim)):zind_dsm]
                Classification_norm[x, y, 0:len(prof_class)] = prof_class
                num_occl = sum(prof_class_buf == 3)
                OcclFrac2D[x, y] = 0 if len(prof_class_buf) == 0 else num_occl / len(prof_class_buf)
                Nhit_norm[x, y, 0:len(prof_class)] = nhit_grid[x, y, zind_dtm:zind_dsm]
                Nmiss_norm[x, y, 0:len(prof_class)] = nmiss_grid[x, y, zind_dtm:zind_dsm]
                Nocc_norm[x, y, 0:len(prof_class)] = nocc_grid[x, y, zind_dtm:zind_dsm]
    else:
        Nhit_norm = np.zeros(nhit_grid.shape, dtype=int)
        Nmiss_norm, Nocc_norm, Classification_norm = (np.zeros(nhit_grid.shape, dtype=int) for _ in range(3))
        OcclFrac2D = np.zeros((dtm.shape[1], dtm.shape[0]))
        chm = np.zeros(dtm.shape)
        max_len_prof = 0
        for y in range(0, dtm.shape[0], 1):
            for x in range(0, dtm.shape[1], 1):
                zind_dtm = int(np.floor((dtm[y, x] - PlotDim[2]) / vox_dim))
                zind_dsm = upstream_last_nonzero(nhit_grid[x, y, :], axis=0)
                chm[y, x] = (zind_dsm - zind_dtm) * vox_dim
                prof_class = classification_grid[x, y, zind_dtm:zind_dsm]
                prof_class_buf = classification_grid[x, y, zind_dtm + int(np.ceil(lower_threshold / vox_dim)):zind_dsm]
                Classification_norm[x, y, 0:len(prof_class)] = prof_class
                num_occl = sum(prof_class_buf == 3)
                OcclFrac2D[x, y] = 0 if len(prof_class_buf) == 0 else num_occl / len(prof_class_buf)
                max_len_prof = max(max_len_prof, len(prof_class))
                Nhit_norm[x, y, 0:len(prof_class)] = nhit_grid[x, y, zind_dtm:zind_dsm]
                Nmiss_norm[x, y, 0:len(prof_class)] = nmiss_grid[x, y, zind_dtm:zind_dsm]
                Nocc_norm[x, y, 0:len(prof_class)] = nocc_grid[x, y, zind_dtm:zind_dsm]
        Classification_norm, Nhit_norm, Nmiss_norm, Nocc_norm = (
            a[:, :, 0:max_len_prof] for a in (Classification_norm, Nhit_norm, Nmiss_norm, Nocc_norm))
    return Nhit_norm, Nmiss_norm, Nocc_norm, Classification_norm, chm, OcclFrac2D


def upstream_classes(nhit, nmiss, nocc):
    c = np.zeros(nhit.shape, dtype=np.uint8)
    c[np.logical_and.reduce((nhit > 0, nmiss >= 0, nocc >= 0))] = 1
    c[np.logical_and.reduce((nhit == 0, nmiss > 0, nocc >= 0))] = 2
    c[np.logical_and.reduce((nhit == 0, nmiss == 0, nocc > 0))] = 3
    c[np.logical_and.reduce((nhit == 0, nmiss == 0, nocc == 0))] = 4
    return c


def _random_counts(shape, seed=0):
    rng = np.random.default_rng(seed)
    nhit = rng.integers(0, 4, shape) * (rng.random(shape) < 0.3)
    nmiss = rng.integers(0, 5, shape) * (rng.random(shape) < 0.5)
    nocc = rng.integers(0, 3, shape) * (rng.random(shape) < 0.4)
    nhit[0, 0, :] = 0  # a column without hits
    return [a.astype(np.uint32) for a in (nhit, nmiss, nocc)]


def _store(tmp_path, counts):
    shape = counts[0].shape

    def read(block):
        return np.stack([c[block] for c in counts])

    store = ox.GridStore(tmp_path, shape)
    store.fill(read)
    return store


# --- tests ----------------------------------------------------------------------------------------------------

def test_grid_store_matches_save_raytracing_output(tmp_path, monkeypatch):
    monkeypatch.setattr(ox, "SLAB_BYTES", 1)  # one column per slab
    counts = _random_counts((5, 4, 7))
    store = _store(tmp_path, counts)
    for name, values in zip(("Nhit", "Nmiss", "Nocc"), counts):
        assert store.arrays[name].dtype == np.int32
        np.testing.assert_array_equal(store.arrays[name], values.astype(np.int32))
    np.testing.assert_array_equal(store.arrays["Classification"], upstream_classes(*counts))
    assert store.arrays["Classification"].dtype == np.uint8


@pytest.mark.parametrize("sigma", [None, 0, 1.5])
def test_hit_surfaces_match_nhit_to_dtm_and_dsm(tmp_path, sigma):
    counts = _random_counts((6, 5, 9), seed=2)
    store = _store(tmp_path, counts)
    dim = [100.0, 200.0, 50.0, 103.0, 202.5, 54.5]
    for index, use_min in ((store.low, True), (store.high, False)):
        ours = ox.smooth_elevation(ox.elevation_from_hits(index, dim, 0.5), sigma)
        np.testing.assert_array_equal(ours, upstream_smooth(upstream_elevation(counts[0], dim, 0.5, use_min), sigma))
    path = tmp_path / "dtm.tif"
    ox.write_elevation(ox.elevation_from_hits(store.low, dim, 0.5), dim, 0.5, path)
    with rasterio.open(path) as raster:
        assert raster.dtypes[0] == "float32" and raster.nodata == -9999.0
        assert raster.transform == rasterio.transform.from_origin(100.0, 202.5, 0.5, 0.5)


@pytest.mark.parametrize("with_dsm", [False, True])
@pytest.mark.parametrize("threshold", [0, 1.0])
def test_normalize_matches_normalize_occlusion_grids(tmp_path, monkeypatch, with_dsm, threshold):
    monkeypatch.setattr(ox, "SLAB_BYTES", 200)
    counts = _random_counts((6, 5, 12), seed=3)
    store = _store(tmp_path, counts)
    dim = [0.0, 0.0, 10.0, 3.0, 2.5, 16.0]
    rng = np.random.default_rng(4)
    dtm = (10.0 + rng.random((5, 6)) * 2).astype(np.float32)
    dtm[0, 1] = 9.0  # below the grid: OccPy's slice then counts from the end
    dsm = (dtm + 1.0 + rng.random((5, 6)) * 3).astype(np.float32) if with_dsm else None
    folder = tmp_path / "norm"
    folder.mkdir()
    ours = ox.normalize(store, dtm, dsm, dim, 0.5, threshold, folder)
    classes = upstream_classes(*counts)
    expected = upstream_normalize(*(c.astype(np.int32) for c in counts), classes, dim, 0.5, dtm, dsm, threshold)
    for name, values in zip(("Nhit_norm", "Nmiss_norm", "Nocc_norm", "Classification_norm", "chm", "OcclFrac2D"),
                            expected):
        assert ours[name].shape == values.shape and ours[name].dtype == values.dtype, name
        np.testing.assert_array_equal(ours[name], values, err_msg=name)


def test_npz_holds_every_member(tmp_path):
    store = _store(tmp_path, _random_counts((3, 3, 4)))
    path = tmp_path / "g.npz"
    ox.write_npz(path, {**store.arrays, "plot_dim": np.arange(6.0)})
    loaded = np.load(path)
    assert sorted(loaded.files) == ["Classification", "Nhit", "Nmiss", "Nocc", "plot_dim"]
    np.testing.assert_array_equal(loaded["Nmiss"], store.arrays["Nmiss"])


def test_ply_writes_occpy_cubes_at_voxel_centres(tmp_path):
    data = np.zeros((3, 2, 4), np.int32)
    data[0, 1, 2], data[2, 0, 0] = 5, 7
    path = tmp_path / "n.ply"
    assert ox.write_ply(path, data, np.array([10.0, 20.0, 30.0]), 0.5) == 2
    raw = path.read_bytes()
    head, body = raw.split(b"end_header\n", 1)
    assert b"element vertex 16" in head and b"element face 24" in head
    assert b"property list uchar int vertex_indices" in head
    vertices = np.frombuffer(body[:16 * 32], dtype=[("X", "<f8"), ("Y", "<f8"), ("Z", "<f8"), ("data", "<f8")])
    centres = np.column_stack([vertices["X"], vertices["Y"], vertices["Z"]]).reshape(-1, 8, 3).mean(axis=1)
    np.testing.assert_allclose(centres, [[10.25, 20.75, 31.25], [11.25, 20.25, 30.25]])
    np.testing.assert_array_equal(vertices["data"][::8], [5, 7])
    faces = np.frombuffer(body[16 * 32:], dtype=[("k", "u1"), ("0", "<i4"), ("1", "<i4"), ("2", "<i4")])
    assert len(faces) == 24 and (faces["k"] == 3).all()
    # util.generate_mesh_data: the same 12 triangles per voxel, offset by 8 vertices
    assert (faces["0"][12], faces["1"][12], faces["2"][12]) == (8, 9, 10)
    # util.calculate_voxel_corners: corner order of the first voxel
    o = 0.25
    expected = np.array([10.25, 20.75, 31.25]) + np.array([[-o, -o, -o], [o, -o, -o], [o, o, -o], [-o, o, -o],
                                                           [-o, -o, o], [o, -o, o], [o, o, o], [-o, o, o]])
    np.testing.assert_allclose(np.column_stack([vertices["X"], vertices["Y"], vertices["Z"]])[:8], expected)


def test_export_size_guard_refuses_before_tracing():
    exports = ox.Exports(grids=Path("g.npz"), max_bytes=1000)
    with pytest.raises(ox.ExportTooLarge, match="--occlusion-export-max-gib"):
        ox.precheck((10, 10, 10), exports)
    ox.precheck((5, 5, 5), ox.Exports(grids=Path("g.npz"), max_bytes=10_000))
    with pytest.raises(ox.ExportTooLarge, match="PLY"):
        ox.precheck((5, 5, 5), ox.Exports(ply=Path("p.zip"), max_bytes=10_000))


def test_transect_and_profile_arrays_follow_occpy():
    rng = np.random.default_rng(5)
    nhit = rng.integers(0, 5, (6, 7, 8))
    classes = rng.integers(0, 5, (6, 7, 8))
    chm = rng.random((7, 6)) * 4
    for axis in (0, 1, 2):
        hit, occl, chm_slice, start, end = ox.transect_slices(nhit, classes, None, "binary", 1, 4, axis, chm)
        assert (start, end) == (1, 4)
        index = [slice(None)] * 3
        index[axis] = slice(1, 4)
        np.testing.assert_array_equal(hit, nhit[tuple(index)].sum(axis=axis))
        np.testing.assert_array_equal(occl, (classes[tuple(index)] == 3).sum(axis=axis) / 3)
    dim = [0.0, 0.0, 0.0, 3.0, 3.5, 4.0]
    heights, percentages = ox.profile_values(classes, dim, 0.5, low_thresh=1.0)
    cut = classes[:, :, 2:]
    np.testing.assert_allclose(heights, np.arange(1.0, 4.0, 0.5)[:cut.shape[2]])
    np.testing.assert_array_equal(percentages[:, 1], (cut == 3).sum(axis=(0, 1)) / (6 * 7) * 100)
    np.testing.assert_array_equal(percentages[:, 2], ((cut == 2) | (cut == 0)).sum(axis=(0, 1)) / (6 * 7) * 100)


@needs_mpl
def test_figures_are_written(tmp_path):
    rng = np.random.default_rng(6)
    nhit = rng.integers(0, 50, (6, 7, 8))
    classes = rng.integers(1, 5, (6, 7, 8))
    dim = [0.0, 0.0, 0.0, 3.0, 3.5, 4.0]
    ox.plot_transect(nhit, classes, dim, 0.5, tmp_path / "t.png", chm=rng.random((7, 6)) * 4, axis=1,
                     mode="fraction", OcclFrac=rng.random((6, 7, 8)))
    ox.plot_profile(classes, dim, 0.5, tmp_path / "p.png", low_thresh=0.5, vertBuffer=1)
    dtm = np.full((7, 6), 1.0)
    dtm[0, 0] = ox.NODATA_VALUE
    ox.plot_terrain_models(dtm, dtm + 3, dim, tmp_path / "d.png")
    for name in ("t.png", "p.png", "d.png"):
        assert (tmp_path / name).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def _las(path, return_number, number_of_returns, header_counts=True):
    header = laspy.LasHeader(point_format=6, version="1.4")
    las = laspy.LasData(header)
    n = len(return_number)
    las.x, las.y, las.z = np.arange(n, dtype=float), np.zeros(n), np.zeros(n)
    las.gps_time = np.arange(n, dtype=float)
    las.return_number, las.number_of_returns = return_number, number_of_returns
    las.write(path)
    if not header_counts:  # a writer that leaves number_of_points_by_return zeroed (LAS 1.4 and legacy fields)
        raw = bytearray(path.read_bytes())
        raw[111:131] = bytes(20)
        raw[255:375] = bytes(120)
        path.write_bytes(bytes(raw))


def test_return_mode_follows_occpy(tmp_path):
    multi, single, zero = tmp_path / "m.las", tmp_path / "s.las", tmp_path / "z.las"
    _las(multi, np.array([1, 2, 1]), np.array([2, 2, 1]))
    _las(single, np.array([1, 1]), np.array([1, 1]))
    _las(zero, np.array([0, 0]), np.array([0, 0]), header_counts=False)
    assert return_mode.detect(multi)[0] == "multi"
    assert return_mode.detect(single)[0] == "single"
    assert return_mode.detect(zero) == ("degenerate_zero", "scan")
    assert return_mode.resolve([multi], "auto", False) == (None, [], {"single_return": "auto"})
    with pytest.raises(ValueError, match="multiple returns"):
        return_mode.resolve([multi], "on", False)
    force, warnings, _ = return_mode.resolve([single], "on", False)
    assert force is True and not warnings
    force, warnings, _ = return_mode.resolve([single], "off", False)
    assert force is False and "only single returns" in warnings[0]
    with pytest.raises(ValueError, match="return-number fields are 0"):
        return_mode.resolve([zero], "off", False)
    # only the first file is probed unless every file is checked
    assert return_mode.resolve([single, multi], "on", False)[0] is True
    with pytest.raises(ValueError, match="disagree"):
        return_mode.resolve([single, multi], "auto", True)


@needs_untwine
def test_cli_grids_equal_the_whole_grid_reference(tmp_path):
    cloud = tmp_path / "flight.laz"
    time, xyz = flight(cloud, seconds=2, rate=300)
    path = tmp_path / "delivered.csv"
    rows = "\n".join(f"{t:.6f},{x:.4f},{y:.4f},{z:.4f}" for t, (x, y, z) in zip(time, xyz))
    path.write_text(f"# format: 3dtrees-trajectory/1\ntime,x,y,z\n{rows}\n")
    out = {name: tmp_path / name for name in ("g.npz", "n.npz", "dtm.tif", "dsm.tif", "v.zip")}
    figures = {name: tmp_path / name for name in ("t.png", "p.png", "d.png")} if HAS_MPL else {}
    plain = [str(tmp_path / "plain.copc.laz"), str(tmp_path / "plain.tif")]
    args = [str(cloud), "--trajectory", str(path), "--voxel", "0.5", "--debug", "--report", str(tmp_path / "r.json")]
    assert main([*args[:-2], "--occlusion-copc", plain[0], "--occlusion-cog", plain[1], "--report",
                 str(tmp_path / "plain.json")]) == 0
    assert main([*args, "--occlusion-copc", str(tmp_path / "o.copc.laz"), "--occlusion-cog", str(tmp_path / "o.tif"),
                 "--occlusion-grids", str(out["g.npz"]), "--occlusion-normalized-grids", str(out["n.npz"]),
                 "--occlusion-dtm-out", str(out["dtm.tif"]), "--occlusion-dsm-out", str(out["dsm.tif"]),
                 "--occlusion-dtm-sigma", "1", "--occlusion-ply", str(out["v.zip"]),
                 *(["--occlusion-transect-png", str(figures["t.png"]), "--occlusion-profile-png",
                    str(figures["p.png"]), "--occlusion-terrain-png", str(figures["d.png"])] if HAS_MPL else [])]) == 0
    grids = np.load(out["g.npz"])
    grid, _ = occlusion._grid([cloud], 0.5)
    time, xyz = occlusion.read_trajectory(path)  # the path as the CLI read it
    counters = dict(echoes_read=0, echoes_outside_path=0, traversed_pulses=0, missing_returns=0)
    expected = trace_reference([cloud], grid, time, xyz, counters)
    for name, values in zip(("Nhit", "Nmiss", "Nocc"), expected):
        np.testing.assert_array_equal(grids[name], values)
    np.testing.assert_array_equal(grids["Classification"], upstream_classes(*expected))
    np.testing.assert_array_equal(grids["plot_dim"], ox.plot_dim(grid))
    # the hit DTM and the normalised grids from it, as OccPy's tutorial chains them
    elevation = upstream_smooth(upstream_elevation(expected[0], ox.plot_dim(grid), 0.5, True), 1)
    with rasterio.open(out["dtm.tif"]) as raster:
        np.testing.assert_array_equal(raster.read(1), elevation.astype(np.float32))
    dtm = ox.read_occpy_raster(out["dtm.tif"], ox.plot_dim(grid), 0.5, *grid.shape[:2])
    reference = upstream_normalize(*expected, upstream_classes(*expected), ox.plot_dim(grid), 0.5, dtm, None)
    normalized = np.load(out["n.npz"])
    for name, values in zip(("Nhit_norm", "Nmiss_norm", "Nocc_norm", "Classification_norm", "chm", "OcclFrac2D"),
                            reference):
        np.testing.assert_array_equal(normalized[name], values, err_msg=name)
    with zipfile.ZipFile(out["v.zip"]) as archive:
        assert {"Nhit.ply", "Classification.ply", "Occl.ply", "Nhit_norm.ply"} <= set(archive.namelist())
    data = json.loads((tmp_path / "r.json").read_text())["occlusion"]["occpy_exports"]
    assert data["normalized"]["ground"] == "hits" and data["normalized"]["top"] == "last_hit"
    for path in figures.values():
        assert path.stat().st_size > 0
    # the default products are unchanged by the exports
    with rasterio.open(plain[1]) as a, rasterio.open(tmp_path / "o.tif") as b:
        np.testing.assert_array_equal(a.read(), b.read())


@needs_untwine
@pytest.mark.parametrize("flag,name", [
    ("--occlusion-grids", "g.npz"), ("--occlusion-normalized-grids", "n.npz"), ("--occlusion-dtm-out", "dtm.tif"),
    ("--occlusion-dsm-out", "dsm.tif"), ("--occlusion-ply", "v.zip"),
    pytest.param("--occlusion-transect-png", "t.png", marks=needs_mpl),
    pytest.param("--occlusion-profile-png", "p.png", marks=needs_mpl),
    pytest.param("--occlusion-terrain-png", "d.png", marks=needs_mpl),
])
def test_each_export_alone_without_dtm(tmp_path, flag, name):
    """Each export on its own, ground and top on auto without a DTM or DSM (they resolve to the hits)."""
    cloud = tmp_path / "flight.laz"
    time, xyz = flight(cloud, seconds=1, rate=200)
    path = tmp_path / "delivered.csv"
    rows = "\n".join(f"{t:.6f},{x:.4f},{y:.4f},{z:.4f}" for t, (x, y, z) in zip(time, xyz))
    path.write_text(f"# format: 3dtrees-trajectory/1\ntime,x,y,z\n{rows}\n")
    assert main([str(cloud), "--trajectory", str(path), "--voxel", "0.5", "--occlusion-copc",
                 str(tmp_path / "o.copc.laz"), "--occlusion-cog", str(tmp_path / "o.tif"), flag,
                 str(tmp_path / name)]) == 0
    assert (tmp_path / name).stat().st_size > 0


def test_exports_need_the_occlusion_products(tmp_path, capsys):
    cloud = tmp_path / "flight.laz"
    flight(cloud, seconds=1, rate=100)
    assert main([str(cloud), "-o", str(tmp_path / "t.csv"), "--occlusion-grids", str(tmp_path / "g.npz")]) == 2
    assert "requires --occlusion-copc and --occlusion-cog" in capsys.readouterr().err
