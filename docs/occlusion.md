# Occlusion

[Back to README](../README.md)


```bash
3dtrees-trajectory standardized/strip1.las standardized/strip2.laz -o trajectory.csv \
  --occlusion-copc occlusion.copc.laz --occlusion-cog occlusion.tif

3dtrees-trajectory standardized/strip1.las standardized/strip2.laz --trajectory delivered.csv \
  --dtm raster/dataset_dtm.tif --occlusion-copc occlusion.copc.laz --occlusion-cog occlusion.tif
```

Supply both occlusion destinations. When `--trajectory` is supplied, occlusion uses that path. With no
`-o` the tool checks the cloud and writes the occlusion products without fitting a path.
A delivered moving-path CSV starts with `time,x,y,z`, optionally preceded by `#` metadata. It needs at least two
positions, finite coordinates, and unique timestamps in the cloud's GPS clock and coordinate system.
Resolve week seconds versus adjusted GPS time before running. Both modes require a moving sensor.

The compiled walker uses the OccPy 0.3.0 grid traversal and linearly interpolates the sensor position for each pulse. Echoes up
to one second outside the path take the nearest endpoint. More distant echoes are counted and skipped.
The tool refuses disjoint time ranges. A voxel is filled (1) if there is a registered return, empty (2)
if seen clear, occluded (3) if only traversed behind returns, or unobserved (4) in the absence of traversal.

Voxel size defaults to 0.5 m. `--voxel` accepts 0.05–10 m.

### Ground

With `--dtm PATH`, the tool uses the terrain
raster cell containing each voxel column centre (nearest-neighbour sampling). The raster tool's 1 m
`<prefix>_dtm.tif` is a supported input. If both inputs declare a real CRS, they must agree. A DTM without a
CRS or with a local placeholder is sampled in the cloud coordinates. When one input has a real CRS and the
other has no usable CRS, the products and debug report record the coordinate assumption. A DTM outside
the cloud triggers a warning and falls back to lowest hits. Nodata and uncovered columns also use lowest hits.
That estimate starts at the centre of the lowest filled voxel per column, fills empty
columns from the nearest estimate and replaces heights more than 2 m above the local 5 m median. Below 0.5 m
voxels the median is taken on 0.5 m cells (median of each cell, then the 5 m median), which keeps it to
seconds at 0.1 m.
The highest filled voxel caps each column.

| File | Contents |
| --- | --- |
| `occlusion.copc.laz` | One point at each voxel centre from ground through canopy top, every class; `--occlusion-skip-empty` leaves the empty voxels out (about 2.5x smaller; `OCCLUSION_COPC_EMPTY` records the choice). Extra dimensions are `occlusion`, `nhit`, `nmiss`, `nocc`, `occluded_fraction` and `height_above_ground`. The fraction is `nocc / (nhit + nmiss + nocc)`, with NaN for unobserved voxels. |
| `occlusion.tif` | North-up COG with one pixel per voxel column and one height band per voxel layer. The default bands are `occluded_0-0.5m`, `occluded_0.5-1m` and so on. Each value is the occluded voxel count divided by the sum of filled, empty and occluded voxels, with NaN when the sum is zero. The final `unobserved_column` band gives the unobserved share of all voxels from ground through canopy top. |

With step `s`, zero-based band `k` covers `[k·s, (k+1)·s)` metres above ground. The pixel size and height-band
step both follow `--voxel` and default to 0.5 m. The COG records the step in `OCCLUSION_BAND_M` and the debug report
records it in `occlusion.cog_band_step_m`.

The COG and COPC carry `OCCLUSION_GROUND` with the value `dtm`, `lowest_hit`, or `dtm+lowest_hit`. Mixed
runs include `OCCLUSION_GROUND_DTM_SHARE` and `OCCLUSION_GROUND_LOWEST_HIT_SHARE`, measured over all
columns in the XY grid. The debug report records `occlusion.ground` and, when a DTM is supplied,
`occlusion.ground_column_shares`.

If there are no qualifying voxels, the COPC is zero bytes and the COG is valid with NaN values. On an
occlusion error both destinations are zero bytes and stderr gives the reason. A combined job can
still return its estimated trajectory after a traversal error. An invalid terrain input exits 2.
The debug report includes traversal counts, in-range class totals and the pooled occluded share per height band.

The first read builds the trajectory sample, indexes record ranges by GPS time and collects their column extrema.
The path selects which echoes overlap the occlusion run. Blocks that intersect a path boundary are decoded to
apply the exact clock limits. Separated returns are joined by GPS time, point source and scanner channel within
each file.

Occlusion uses independent workers over disjoint GPS-time windows. Workers seek the original LAS/LAZ and
trace each complete pulse once. They use the same voxel lattice and store compact counts between the ground
and canopy. The planner splits a window further in time when its working memory or echo count exceeds the
budget. Set the planning ceiling with `--grid-memory-gib` (16 GiB by default). At runtime the scheduler reserves
the estimated memory of each window within the available cgroup memory and `--threads` limit. Clean file
cache is reclaimable. Dirty and writeback pages count toward the working budget. The scheduler adjusts
subsequent reservations using each completed window's peak RSS. If a worker runs out of memory, the job exits
with code 127 so the scheduler or operator can retry it with more memory.

GPS-time windows each cover most of the plot, so their counts repeat the grid once per window. When that
total would exceed 8 GiB (fine voxels or large flights), the job tiles the XY extent into square tiles of about
1 GiB of counts each (at least one per worker). A spill pass decodes the cloud once in GPS-time windows, pairs
pulses exactly as the time windows do and appends each pulse (float64 echo and sensor positions) to the spill
file of every tile its ray can pass over. Each tile then traces only its own pulses and counts only its columns.
Rays still step through the whole grid, so counts, classes and products equal those of time windows byte for
byte, and each pulse's statistics are counted once, by the tile holding its last echo. The spill is removed once
every tile is counted. The debug report records the choice in `occlusion.time_windows` (`partition`: `gps_time`
or `xy_tiles`) and the spill size under the `spill pulses to tiles` stage.

Workers merge counts and classify independent voxel blocks. The writer publishes COPC records and raster windows
in grid order. Repeat the same command to resume an interrupted run and reuse finished windows. Keep the
`.occlusion-*` checkpoint beside the COPC until both outputs are published. A checkpoint write failure
from exhausted storage reports exit code 2.
A merged COPC can supply the trajectory estimate. For occlusion, supply the standardized LAS/LAZ collection.

`--occlusion-collinear-sensor` (auto, on, off) mirrors OccPy's `move_senspos_to_collinearity`
(`Pulse::moveSensorPosToLine`, OccPy 0.3.0): each complete multi-return pulse's sensor position is projected onto
the line through its first and last return; single returns keep the path position. OccPy leaves it off and
recommends it when returns are missed; `auto` (default) applies it to a delivered path whose median miss to the
pulse lines exceeds 0.1 m, typically a GNSS/IMU path without the scanner lever arm. On dataset 1925 (0.248 m
forward lever arm) it raises the occluded share from 0.15 % to 3.07 % at 0.5 m and from 6.3 % to 22.4 % at
0.1 m, agreeing voxel-wise with OccPy run with the option (99.998 % and 99.98 %). Products record
`OCCLUSION_SENSOR` (`path` or `collinear`).

The delivered path is used for every occlusion ray when supplied. `OCCLUSION_DELIVERED_MISS_FLAG` records whether
the median perpendicular distance from that path to usable pulse lines exceeds 0.1 m. Its values are `true`,
`false`, and `unavailable` when there are no usable lines. A CSV produced in the same run records the result
as `# delivered_path_miss_flag:`. OccPy traces single-return shots independently.

Both occlusion products record the path source (`OCCLUSION_TRAJECTORY`), path method
(`OCCLUSION_PATH_METHOD`), quality (`OCCLUSION_QUALITY`), any warnings (`OCCLUSION_WARNINGS`), and the
delivered-path miss flag when applicable. A scan-angle estimate is marked `rough`. The COG stores these as
dataset tags. The COPC stores the same keys in the `3dtrees` extended variable length record (record ID 1).

COPC indexing and COG conversion use temporary files beside the product destinations. The job needs space for
the uncompressed voxel LAS, intermediate TIFF and final outputs. Wide rasters use a band-interleaved
intermediate and up to four job slots for the COG conversion. They skip intermediate compression when scratch
has room for the uncompressed raster. The image includes Untwine 1.5.1. For local
runs, install the package with `python -m pip install .` using a C++17 compiler and set
`TRAJECTORY_UNTWINE` to an executable Untwine 1.5.1 installation.

Untwine randomizes COPC overview sampling. For regression checks, compare decoded records in voxel-centre order.
[Untwine 1.5.1 sampling implementation](https://github.com/hobuinc/untwine/blob/1.5.1/bu/Processor.cpp#L99-L126)

## Voxel size

`--voxel` sets both the voxel edge and the COG height-band step (default 0.5 m; CLI range 0.05–10 m, Galaxy form
0.25–2 m). Memory grows steeply below 0.5 m: dataset 1844 (7.7 GB) peaked at 6.3 GiB with 0.5 m and 35.9 GiB with
0.25 m, about (0.5/voxel)^2.5. See [resources.md](resources.md#voxel-size).

## OccPy options and TLS

The occlusion follows OccPy 0.3.0 (Kükenbrink et al. 2017; MIT, Daniel Kükenbrink) voxel by voxel. On dataset 1925
and on OccPy's TLS demo (Zenodo 21281997), every voxel's class and hit, miss and occluded counts equal upstream
OccPy 45b60f2 on the same float grid.

| Option | OccPy setting | Default |
| --- | --- | --- |
| `--occlusion-extent MINX MINY MINZ MAXX MAXY MAXZ` | `plot_dim` (maxima extended to whole voxels) | cloud bounding box |
| `--occlusion-collinear-sensor auto/on/off` | `move_senspos_to_collinearity` | auto: on for a delivered path missing the pulse lines by > 0.1 m |
| `--occlusion-cleanup-incomplete-pulses` | `cleanup_incomplete_pulses` | off: incomplete pulses are skipped |
| `--dsm PATH` | DSM in `normalize_occlusion_output`: each column up to, not including, the DSM voxel | highest hit |
| `--occlusion-lower-threshold M` | `lower_threshold` and `OcclFrac2D`: an extra COG band, occluded over all voxels from ground + M to the top; with `--dtm` the DTM is read as OccPy does (crop, bilinear at voxel size, fill nodata) | no band |
| `--scan-positions CSV` (+ `--scan-ids`, `--scan-id-slice START END`) | TLS: one file per scan, sensor at the scan position (`define_sensor_pos`, `str_idxs_ScanPosID`) | moving path |

TLS reads OccPy's sensor-position file (`#Name,X,Y,Z,...`) or a 3Dtrees station CSV (name, x, y, z). Each cloud's scan
id is its file name without extension, the given `--scan-ids`, or the slice of the file name or id; clouds without a
position are skipped with a warning, as in OccPy. TLS runs occlusion only (no `-o`, no `--trajectory`) and needs
GPS time to group returns into pulses.

## OccPy outputs

OccPy's remaining outputs are available on request. They need `--occlusion-copc` and `--occlusion-cog`, keep the
counts for every voxel of the grid (not only the ground-to-canopy band), and leave the COPC and COG unchanged. The
code is ported from OccPy 0.3.0 (Daniel Kükenbrink, MIT) and credited in `occpy_exports.py`. On dataset 1925 at 0.5 m
and 0.1 m every array below equals upstream OccPy 45b60f2 on the same grid (local parity runs, 10 Dec 2026).

| Option | OccPy function | Output |
| --- | --- | --- |
| `--occlusion-grids NPZ` | `OccPy.save_raytracing_output` | `Nhit`, `Nmiss`, `Nocc` (int32), `Classification` (uint8, 1 filled, 2 empty, 3 occluded, 4 unobserved), indexed `[x, y, z]` from the grid minimum, plus `plot_dim` and `vox_dim` |
| `--occlusion-dtm-out TIF`, `--occlusion-dtm-sigma S` | `terrainmodel.nhit_to_dtm` (`smoothing_sigma`) | lowest hit per column at the voxel centre, nodata −9999, optional nodata-aware Gaussian smoothing in voxels |
| `--occlusion-dsm-out TIF`, `--occlusion-dsm-sigma S` | `terrainmodel.nhit_to_dsm` | highest hit per column, as above |
| `--occlusion-normalized-grids NPZ` | `util.normalize_occlusion_grids` | `Nhit_norm`, `Nmiss_norm`, `Nocc_norm`, `Classification_norm` (int64, `[x, y, layer above ground]`), `chm` (`[y, x]` from the south) and `OcclFrac2D` (`[x, y]`, with `--occlusion-lower-threshold`) |
| `--occlusion-normalize-ground auto/dtm/hits` | DTM file given to `normalize_occlusion_output` | auto: `--dtm` when given, else the hit DTM (with `--occlusion-dtm-sigma`) |
| `--occlusion-normalize-top auto/dsm/hits/last_hit` | DSM file, or none (last hit per column) | auto: `--dsm` when given, else last hit |
| `--occlusion-ply ZIP` | `output_voxels` (`util.prepare_ply`, `OSToolBox.write_ply`) | binary PLY meshes `Nhit`, `Nmiss`, `Nocc`, `Classification`, `Occl` and, with the normalised grids, the four `_norm` meshes |
| `--occlusion-transect-png PNG` (+ `-axis 0/1/2`, `-range START END`, `-mode binary/fraction`, `-vert-buffer M`, `-nhit-range MIN MAX`) | `visualization.plot_transect` on the normalised grids with their CHM | transect figure |
| `--occlusion-profile-png PNG` (+ `-low-threshold M`, `-vert-buffer M`, `-max-percentage P`) | `visualization.plot_profile` on `Classification_norm` | vertical profile of filled, occluded and empty voxels |
| `--occlusion-terrain-png PNG` | `visualization.plot_terrain_models` | hit DTM, DSM and CHM side by side |
| `--occlusion-single-return auto/on/off` | `single_return` | auto: each echo by its own return fields |
| `--occlusion-check-returns-all-files` | `check_returns_all_files` | probe the first file only |
| `--occlusion-export-max-gib G` | — | 8: refuse larger grid, normalised or PLY exports before tracing (exit 2) |

Notes:

- **Size.** The grids take 13 bytes per voxel and the normalised grids up to 32 more, uncompressed; the `.npz` files
  are deflated. The PLY meshes take 412 bytes per written voxel, and the `Classification` mesh writes every voxel of
  the grid. 1925 at 0.1 m (111 M voxels) holds 1.4 GB of grids, but its PLY meshes would need about 108 GiB and are
  refused under the default limit. A 7-billion-point flight at 0.1 m (about 200 GB of grids) needs a restricted
  `--occlusion-extent`. Scratch also holds the whole-grid counts (12 bytes per voxel).
- **PLY placement.** The meshes use OccPy's vertex and face layout (8 corners in `calculate_voxel_corners` order,
  12 triangles per voxel, `X, Y, Z, data` as float64) but place each cube on its own voxel centre. OccPy's
  `array_3d_to_2d` pairs the values with `np.meshgrid` coordinates in `xy` order, so X and Y are swapped on non-square
  grids, and it uses the voxel minimum as the cube centre (half a voxel off). The normalised meshes use the height
  above ground for Z. OccPy's `Occl` mesh holds the class-4 (unobserved) voxels; it is kept as named.
- **Fraction transects** use the per-voxel occluded fraction (Nocc over all passes) of the normalised grids as the
  `OcclFrac` grid OccPy expects; OccPy does not produce that grid itself.
- **Return mode.** The tracer groups each echo by its own return fields, so `single_return` changes no voxel here:
  `on` traces every echo as its own pulse after OccPy's checks (it refuses multi-return data), `off` refuses all-zero
  return fields and warns on single-return data, and `--occlusion-check-returns-all-files` refuses files that
  disagree. The probe trusts the LAS header counts when they add up, else it scans the return fields, as OccPy does.
- **Not applicable.** `points_per_iter` (the tool streams GPS-time windows and tiles) and `is_mobile` (a moving path
  or `--scan-positions` decides it). The pyvista and interactive viewers need a display and are not ported; the
  3Dtrees viewer shows the COPC. RIEGL RXP/RDBX input (`OccPyRIEGL`) needs RIEGL's proprietary libraries and is not
  supported.
