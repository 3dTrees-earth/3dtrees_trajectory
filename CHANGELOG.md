# Changelog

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
