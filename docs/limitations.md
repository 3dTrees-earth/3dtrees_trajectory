# Limitations and plans

[Back to README](../README.md)

## Not supported in 1.0.1

- **TLS without GPS time**: TLS scans need GPS time to group returns into pulses (OccPy can trace single-return
  scans without it). The 3Dtrees platform does not start the tool for TLS.
- **Single returns without a scan angle** need a delivered path (exit 4 otherwise), unless the file holds shots with
  first and last returns stored apart (see [path-estimation.md](path-estimation.md#pulse-pairing)).
- **Real Earth-centred coordinates** (EPSG:4978 far from the origin) are refused; reproject the cloud first.
- **Local against EPSG** delivered paths cannot be aligned; occlusion is refused for them.
- **Rounded or offset delivered paths** (e.g. DJI POS rounded to 0.001°, lever-arm offsets) are used as given for the
  path; for occlusion `--occlusion-collinear-sensor` (auto by default) moves multi-return sensors onto the pulse lines.
- **Turns and transits outside the cloud** have no estimated positions.
- **Very large flights at 0.1 m**: 2585 (70 GB, 7 B points, 2.7 km²) at 0.1 m spilled 2.0 TB of pulses to scratch
  (each pulse goes to every tile its ray reaches) and traced 7 of 163 tiles in 3.3 h with 10 cores (~27 GiB memory),
  so it was stopped. Keep such flights at 0.5 m; 0.1 m is measured up to 1844 (7.7 GB, 678 M points, 53 min).
- GPS week rolls and independent flights that share the same clock and point source should be split before
  processing.

## Planned

- Per-tile main-process memory for very large areas at fine voxels.
- Rays that stop at the terrain.
- An area-of-interest crop of the voxel grid.
- A Livox keyframe adapter for SLAM paths.
