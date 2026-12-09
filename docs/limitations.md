# Limitations and plans

[Back to README](../README.md)

## Not supported in 1.1.0

- **TLS without GPS time**: TLS scans need GPS time to group returns into pulses (OccPy can trace single-return
  scans without it). The 3Dtrees platform does not start the tool for TLS.
- **Single returns without a scan angle** need a delivered path (exit 4 otherwise), unless the file holds shots with
  first and last returns stored apart (see [path-estimation.md](path-estimation.md#pulse-pairing)).
- **Real Earth-centred coordinates** (EPSG:4978 far from the origin) are refused; reproject the cloud first.
- **Local against EPSG** delivered paths cannot be aligned; occlusion is refused for them.
- **Rounded or offset delivered paths** (e.g. DJI POS rounded to 0.001°, lever-arm offsets) are used as given for the
  path; for occlusion `--occlusion-collinear-sensor` (auto by default) moves multi-return sensors onto the pulse lines.
- **Turns and transits outside the cloud** have no estimated positions.
- **Very large areas at 0.1 m**: the main process keeps per-column arrays for the whole plot (2585, 2.7 km²: 57 GiB),
  above the 140 GB Galaxy class with workers.
- GPS week rolls and independent flights that share the same clock and point source should be split before
  processing.

## Planned

- Per-tile main-process memory for very large areas at fine voxels.
- Rays that stop at the terrain.
- An area-of-interest crop of the voxel grid.
- A Livox keyframe adapter for SLAM paths.
