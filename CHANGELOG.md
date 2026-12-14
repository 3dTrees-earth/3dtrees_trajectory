# Changelog

## 1.0.1

Occlusion follows OccPy 0.3.0 (Kükenbrink et al. 2017; dkueken/OccPy, MIT) voxel by voxel and gains every OccPy
capability except RIEGL raw input (RXP/RDBX needs RIEGL's proprietary libraries). On dataset 1925 and on OccPy's TLS demo, each voxel's class and hit, miss and occluded counts equal
upstream OccPy 45b60f2 on the same float grid (0 mismatches at 0.5 m and 0.1 m).

- **Exact OccPy traversal.** Echo coordinates are no longer nudged by `voxel·1e-7`, and rays step on the uncropped
  grid as OccPy steps on its plot, so ties at voxel faces resolve as in OccPy. At 0.5 m the 1925 production COG keeps
  every pixel.
- **Collinear sensor positions** (`--occlusion-collinear-sensor auto|on|off`, OccPy `move_senspos_to_collinearity`):
  each multi-return pulse's sensor moves onto its first–last return line. `auto` (default) applies it to a delivered
  path whose median miss exceeds 0.1 m, e.g. a GNSS/IMU path without the scanner lever arm (1925: 0.248 m forward;
  occluded share 0.15 % → 3.07 % at 0.5 m, 6.3 % → 22.4 % at 0.1 m). Products record `OCCLUSION_SENSOR`.
- **OccPy options**: `--occlusion-extent` (plot_dim), `--dsm` (canopy top), `--occlusion-lower-threshold` (adds OccPy's
  column fraction OcclFrac2D as a COG band; with `--dtm` the DTM is read as OccPy reads it),
  `--occlusion-cleanup-incomplete-pulses` (cleanup_incomplete_pulses). All off by default.
- **OccPy outputs on request** (OccPy 0.3.0, Daniel Kükenbrink, MIT): the whole-grid `Nhit`, `Nmiss`, `Nocc` and
  `Classification` arrays (`--occlusion-grids`), DTM and DSM from the hits with OccPy's optional smoothing
  (`--occlusion-dtm-out`, `--occlusion-dsm-out`, `--occlusion-dtm-sigma`, `--occlusion-dsm-sigma`), the
  height-normalised grids with CHM and OcclFrac2D (`--occlusion-normalized-grids`, ground and top selectable),
  PLY voxel meshes (`--occlusion-ply`) and the transect, profile and terrain figures (`--occlusion-transect-png`,
  `--occlusion-profile-png`, `--occlusion-terrain-png`). On 1925 at 0.5 m and 0.1 m every array equals upstream
  OccPy 45b60f2. The COPC and COG are unchanged. Exports above `--occlusion-export-max-gib` (8) are refused
  before tracing.
- **Return-mode switches** `--occlusion-single-return auto|on|off` and `--occlusion-check-returns-all-files`
  (OccPy `single_return`, `check_returns_all_files`), with OccPy's refusals and warnings.
- The image adds matplotlib 3.11.2 for the figures.
- **TLS** (`--scan-positions`, `--scan-ids`, `--scan-id-slice`): one file per scan, pulses start at the scan
  position, scans linked to positions as in OccPy. Needs GPS time. The 3Dtrees default workflow stays ULS/MLS.
- **0.1 m voxels on large flights.** When GPS-time windows would repeat the grid (more than 8 GiB of counts), the
  cloud is decoded once and each pulse is spilled to the square XY tiles its ray can reach; tiles count only their
  own columns. Products are byte-identical to time windows. 1844 (7.7 GB, 678 M points) at 0.1 m: 47 min, 7 GiB
  main and 15.5 GiB worker memory, 48 GB counts (1.0.0 could not plan it).
- The lowest-hit ground median runs on 0.5 m cells below 0.5 m voxels (minutes → seconds at 0.1 m).
- The COG now uses DEFLATE without a predictor. At 0.1 m on dataset 1925 it is about half the size with identical
  pixels, and `tifffile` can read it without `imagecodecs`.
- COG overviews are built before the COG copy (3.5x faster for many bands) with nearest resampling: overview pixels
  are real column shares (the driver's cubic default gave −0.16 to 1.20). Full-resolution pixels are unchanged.
- Untwine's temporary bins and the voxel LAS are removed as soon as the COPC exists; band intermediates above
  8 GiB are written compressed.
- **Memory**: block column extrema are kept on scratch instead of in memory (2585 at 0.1 m: 57.8 → 0.6 GiB while
  reading) and tracing jobs carry only their own layer ranges. 2014 and 1844 at 0.1 m now need 6.7–7.9 GiB in
  total (main and workers); the peak is the COG driver's full-width strip, kept for the proper COG layout and 2–4x
  smaller files than a band-interleaved GeoTIFF. The debug report records `peak_anon_bytes`, the job's private
  memory peak, for sizing Galaxy requests.

## 1.0.0

Re-cut of 1.0.0 (8 Dec 2026):

- The occlusion COPC holds every class, empty (seen-through) voxels included, so viewers can show free space beside filled, occluded and unobserved voxels. `--occlusion-skip-empty` restores the smaller file without them (about 2.5x smaller); the COG is unchanged. Both products record the choice in `OCCLUSION_COPC_EMPTY`.

Re-cut of 1.0.0 (24 Nov 2026):

- Requested occlusion that cannot run (COPC input, delivered paths that cannot be aligned or cover under half the pulses, terrain errors) now fails the job with exit 2 and empties every product, instead of exiting 0 with empty occlusion outputs that a downstream tool could take for a result.
- The GeoJSON map layer is no longer written (`--geojson` and `3dtrees-trajectory-geojson` are removed): nothing displays it; the viewer and map read the trajectory CSV. The CSV, COPC and COG are unchanged.
- Treat a geocentric CRS on a cloud centred within 1,000 km of the origin as a local placeholder. Reject Earth-centred inputs at or beyond that distance with exit 2.
- Accept terrain rasters without a CRS in the cloud coordinates. Warn when assuming a CRS for one input or falling back to lowest hits because the raster is outside the cloud.
- Return exit 127 for memory exhaustion and worker kills, with a debug refusal report and empty products at safe destinations.
- When a delivered path's times cover less than half of the cloud's GPS-time span, its declared clock (`# time_system`: `unix_utc`, `gps_unix`, `gps_adjusted`, or `gps_sow` with `gps_week`) is converted to the cloud's GPS week seconds or adjusted GPS time, with leap seconds. A path on another clock than its cloud then lines up (tested on a week-seconds crop of 2018). The conversion is noted in `OCCLUSION_WARNINGS` and in the report's `delivered_path_check`.
- Write `# crs: local` (CSV), `"crs": "local"` (debug report) when the cloud has no usable CRS, in place of `unknown`; a compound CRS writes its horizontal EPSG and its vertical EPSG in `# vertical_crs`. Path CSVs with `# crs: unknown` still read as local.
- The path is fitted from **all pulses** by default. Plain LAS/LAZ without a delivered path are streamed in GPS-time windows with bounded memory (1844: 35 s and 0.46 GiB, previously 130 s and 34.5 GiB with `--full`; raw 2585: 533 s, 0.5 GiB process RSS, ~83 GB scratch). Outputs equal the whole-cloud all-pulse fit byte for byte. COPC, delivered-path runs and pairing fallbacks use a bounded sample with a warning. `--sample` keeps the earlier default; `--full` is still accepted.
- Documentation: a short README and detailed pages under `docs/` (inputs, path estimation, delivered paths, occlusion, outputs, command line, resources, validation, platform, limitations).
- When strict pairing fails for a file, shots whose returns are stored apart with intermediate returns missing (e.g. LiDAR360: first and declared last return, return 2 of 3 dropped) are joined by GPS time and point source and give first-to-last lines for the path; the file is still traced as single-return. Files that pair normally are unchanged (2587: lines, 1.7 mm from its delivered path; was refused as single without scan angle).
- `--trajectory` takes one or more delivered paths. Each pulse segment (input file, point source, contiguous GPS time) uses the path that covers it, or among overlapping paths the one with the lowest return-line miss; duplicates collapse, uncovered pulses are skipped with a warning, under 50 % coverage occlusion is refused. CSV: `# delivered_path_files`, `# delivered_path_coverage`. One path over the whole cloud is traced as before.
- The trajectory CSV declares `# format: 3dtrees-trajectory/estimated` (was `/2`), so estimated paths are told apart from uploaded ones (`/1`, `/2` with names). Columns and other header keys are unchanged.
- A delivered path in another EPSG CRS is converted to the cloud's CRS (3D when both declare a vertical EPSG) before the miss check, noted in `OCCLUSION_WARNINGS` and `delivered_path_check.crs_converted`. A local path with an EPSG cloud (or the reverse) or a failed conversion is refused for occlusion with the supplementary note; a path without a `# crs:` line is assumed to be in the cloud's CRS, with a warning.

First cut:

- Estimate a moving lidar trajectory from one standardized ULS or MLS collection of scanner-order LAS/LAZ files. The inputs need finite, varying GPS time in a common time system and metric coordinates. A time-aligned delivered path can drive occlusion directly. An optional terrain GeoTIFF must share the point cloud's CRS.
- Write a 3Dtrees trajectory CSV and GeoJSON, an occlusion voxel COPC and an occlusion height-band COG. Use `--debug` for a JSON report with quality, refusal reasons, and resource measurements.
- In the 3Dtrees workflow, run after Raster for ULS and MLS when each standardized file has varying GPS time and can use multiple returns, a nonzero single-return scan angle, or a standardized delivered path with timestamps. The CLI validates the clock and the selected method at runtime.
- Exit 0 indicates success. Exit 2 covers invalid inputs, static scans, and hard resource or output failures. Exit 3 means GPS time cannot support a moving path. Exit 4 means the tool could not estimate a usable path. Refusals print their reason and leave requested products empty at safe paths.
- Occlusion requires scanner-order files and uses 0.5 m voxels by default. A merged input COPC supports path estimation only. TLS station support is planned for 1.1.
- Compared with the round-10 candidate, the product version string changes to `1.0.0` in the CSV converter header and debug JSON. Product schemas and scientific results are the same.
