"""Estimate the sensor path of moving lidar (ULS, MLS) from its point cloud, and map what the sensor could not
see (occlusion) along that path or along a delivered one."""
from __future__ import annotations

import argparse
import errno
import math
import os
import sys
from contextlib import ExitStack
from pathlib import Path
from struct import error as StructError

from . import __version__
from .coverage import NoTrajectory, UnusableTime
from .publish import write_empty, write_report
from .resources import RunResources, decoding_threads, memory_failure, raise_if_oom


# Without the streamed fit, all pulses would have to be held in memory; the reader samples instead. Tests set
# this to compare the streamed fit with the whole-cloud fit.
FULL_IN_MEMORY = False
SUPPLEMENTARY_PATH_NOTE = "Keep the delivered path as supplementary data on the dataset; it will be added once supported."


def _supplementary(reason: str) -> str:
    return f"{reason} {SUPPLEMENTARY_PATH_NOTE}"


def _validate_paths(outputs: tuple[Path, ...], inputs: list[Path]) -> None:
    """Keep output replacement away from inputs and other destinations."""
    for index, path in enumerate(outputs):
        for other in outputs[:index]:
            if _paths_overlap(path, other):
                raise ValueError("All products and the report need separate output paths.")
    if any(_paths_overlap(output, item) for output in outputs for item in inputs):
        raise ValueError("Output paths must differ from input paths.")
    # Publishing replaces the directory entry, so a hard link at an output
    # destination leaves the existing input inode untouched.


def _paths_overlap(first: Path, second: Path) -> bool:
    return first == second or first in second.parents or second in first.parents


def main(argv: list[str] | None = None) -> int:
    try:
        with ExitStack() as output_locks:
            return _run(argv, output_locks)
    except Exception as error:
        if not (detail := memory_failure(error)):
            raise
    print(f"error: {_oom_message(detail)}", file=sys.stderr)
    return 127


def _oom_message(detail: str) -> str:
    return f"out of memory: {detail}; rerun with more memory"


def _oom_refusal(detail, args, products, report_path, resources, threads) -> int:
    reason = _oom_message(detail)
    print(f"error: {reason}", file=sys.stderr)
    for path in products:
        try:
            write_empty(path)
        except (OSError, MemoryError) as error:
            print(f"error: cannot publish empty output {path}: {error}", file=sys.stderr)
    if report_path is not None:
        try:
            write_report(report_path, {
                "tool": f"3dtrees_trajectory {__version__}", "files": [str(path) for path in args.clouds],
                "positions": 0, "quality": "none", "exit_code": 127, "error": reason,
                "resources": resources.report(threads, 0), "stages": resources.stages,
            })
        except (OSError, MemoryError) as error:
            print(f"error: cannot write report {report_path}: {error}", file=sys.stderr)
    return 127


COPC_OCCLUSION = "Occlusion requires scanner-order LAS/LAZ. Supply the standardized files instead of COPC."


def _is_copc_file(path) -> bool:
    """COPC from the raw LAS header (its first VLR is copc/1), before any native library is loaded."""
    try:
        with open(path, "rb") as stream:
            head = stream.read(4096)
        size, vlrs = int.from_bytes(head[94:96], "little"), int.from_bytes(head[100:104], "little")
        return head[:4] == b"LASF" and vlrs > 0 and head[size + 2:size + 6] == b"copc" and \
            int.from_bytes(head[size + 18:size + 20], "little") == 1
    except OSError:
        return False  # unreadable inputs are reported by the regular checks


def _run(argv, output_locks) -> int:
    resources = RunResources()
    parser = argparse.ArgumentParser(prog="3dtrees-trajectory", description=__doc__, allow_abbrev=False)
    parser.add_argument("clouds", nargs="*", type=Path, help="standardized LAS/LAZ files from one dataset, in collection order")
    parser.add_argument("-o", "--output", type=Path, help="3Dtrees trajectory CSV")
    parser.add_argument("--debug", action="store_true", help="write a JSON quality and resource report")
    parser.add_argument("--report", type=Path,
                        help="debug report path (requires --debug, defaults next to the CSV, required without a CSV)")
    parser.add_argument("--no-platform-check", action="store_true", help="skip static (TLS) cloud detection when estimating a path")
    parser.add_argument("--interval", default="0.5", help="seconds per position (default 0.5)")
    parser.add_argument("--threads", help="maximum decoding threads and GPS-time window workers (defaults to GALAXY_SLOTS or 10)")
    parser.add_argument("--sample", action="store_true",
                        help="fit the path from a bounded sample of pulses instead of all pulses (the default)")
    parser.add_argument("--full", action="store_true", help=argparse.SUPPRESS)  # all pulses is the default now
    parser.add_argument("--trajectory", type=Path, nargs="+", action="extend",
                        help="one or more delivered paths (3Dtrees trajectory CSVs); used for occlusion instead of "
                             "estimating one. Each part of the cloud uses the path that covers its time and fits best")
    parser.add_argument("--occlusion-copc", type=Path, help="occlusion voxels as COPC (with --occlusion-cog)")
    parser.add_argument("--occlusion-cog", type=Path,
                        help="occluded share above ground as a COG, with one height band per voxel layer (default 0.5 m)")
    parser.add_argument("--occlusion-skip-empty", action="store_true",
                        help="leave empty (seen-through) voxels out of the occlusion COPC, which is then about 2.5x "
                             "smaller; by default the COPC holds every class")
    parser.add_argument("--occlusion-collinear-sensor", choices=("auto", "on", "off"), default="auto",
                        help="move each multi-return pulse's sensor position onto the line through its first and "
                             "last return (OccPy's move_senspos_to_collinearity). auto: only for a delivered path "
                             "whose median miss to the pulse lines exceeds 0.1 m (default)")
    parser.add_argument("--dtm", type=Path,
                        help="terrain raster in the cloud CRS for occlusion (nearest cell, lowest hits in gaps)")
    parser.add_argument("--dsm", type=Path,
                        help="surface raster in the cloud CRS as the occlusion canopy top (OccPy's DSM: each column "
                             "up to, not including, the DSM voxel; highest hits in gaps)")
    parser.add_argument("--scan-positions", type=Path,
                        help="TLS: scan positions (OccPy's sensor-position file, #Name,X,Y,Z, or a 3Dtrees station "
                             "CSV). Each cloud is one scan; its pulses start at its scan position (OccPy TLS mode)")
    parser.add_argument("--scan-ids", nargs="+", metavar="ID",
                        help="TLS: scan id of each cloud in order (default: the file name without extension)")
    parser.add_argument("--scan-id-slice", type=int, nargs=2, metavar=("START", "END"),
                        help="TLS: take the scan id as this slice of the file name or given id "
                             "(OccPy's str_idxs_ScanPosID)")
    parser.add_argument("--occlusion-extent", type=float, nargs=6, metavar=("MINX", "MINY", "MINZ", "MAXX", "MAXY", "MAXZ"),
                        help="occlusion grid extent (OccPy's plot_dim), maxima extended to whole voxels; "
                             "default: the cloud's bounding box")
    parser.add_argument("--occlusion-lower-threshold", type=float, metavar="M",
                        help="add a COG band with OccPy's column occlusion fraction (OcclFrac2D): occluded over all "
                             "voxels from ground + M metres to the canopy top")
    parser.add_argument("--occlusion-cleanup-incomplete-pulses", action="store_true",
                        help="renumber the returns of incomplete pulses and trace them (OccPy's "
                             "cleanup_incomplete_pulses); by default they are left out")
    exports = parser.add_argument_group(
        "OccPy outputs", "optional, as OccPy writes them (OccPy 0.3.0, MIT, Daniel Kuekenbrink). The counts are then "
        "kept for every voxel of the grid; all of them need --occlusion-copc and --occlusion-cog")
    exports.add_argument("--occlusion-grids", type=Path, metavar="NPZ",
                         help="Nhit, Nmiss, Nocc (int32) and Classification (uint8) of the whole grid, indexed "
                              "[x, y, z] from the grid minimum, with plot_dim and vox_dim (save_raytracing_output)")
    exports.add_argument("--occlusion-normalized-grids", type=Path, metavar="NPZ",
                         help="height-normalised Nhit_norm, Nmiss_norm, Nocc_norm, Classification_norm, chm and "
                              "OcclFrac2D (util.normalize_occlusion_grids)")
    exports.add_argument("--occlusion-normalize-ground", choices=("auto", "dtm", "hits"), default="auto",
                         help="ground of the normalised grids and figures: the --dtm raster or the lowest hit per "
                              "column (terrainmodel.nhit_to_dtm); auto: --dtm when given, else hits")
    exports.add_argument("--occlusion-normalize-top", choices=("auto", "dsm", "hits", "last_hit"), default="auto",
                         help="top of the normalised columns: the --dsm raster, the highest hit raster "
                              "(nhit_to_dsm), or OccPy's no-DSM rule (last hit, last_hit); auto: --dsm when given, "
                              "else last_hit")
    exports.add_argument("--occlusion-dtm-out", type=Path, metavar="TIF",
                         help="terrain from the lowest hit per column (terrainmodel.nhit_to_dtm)")
    exports.add_argument("--occlusion-dsm-out", type=Path, metavar="TIF",
                         help="surface from the highest hit per column (terrainmodel.nhit_to_dsm)")
    exports.add_argument("--occlusion-dtm-sigma", type=float, metavar="VOXELS",
                         help="Gaussian smoothing of the hit terrain in voxels (nhit_to_dtm smoothing_sigma); none "
                              "by default")
    exports.add_argument("--occlusion-dsm-sigma", type=float, metavar="VOXELS",
                         help="Gaussian smoothing of the hit surface in voxels (nhit_to_dsm smoothing_sigma)")
    exports.add_argument("--occlusion-ply", type=Path, metavar="ZIP",
                         help="PLY voxel meshes (output_voxels): Nhit, Nmiss, Nocc, Classification, Occl and, with "
                              "the normalised grids, their _norm meshes")
    exports.add_argument("--occlusion-transect-png", type=Path, metavar="PNG",
                         help="transect figure of the normalised grids (visualization.plot_transect)")
    exports.add_argument("--occlusion-transect-axis", type=int, choices=(0, 1, 2), default=0,
                         help="0: YZ (projected along X, default), 1: XZ, 2: XY")
    exports.add_argument("--occlusion-transect-range", type=int, nargs=2, metavar=("START", "END"),
                         help="voxel indices along the axis (default: the whole axis)")
    exports.add_argument("--occlusion-transect-mode", choices=("binary", "fraction"), default="binary",
                         help="binary: share of occluded voxels on fixed scales; fraction (axis 1): mean voxel "
                              "occluded fraction above 0.8 on stretched scales")
    exports.add_argument("--occlusion-transect-vert-buffer", type=float, default=0, metavar="M",
                         help="padding above the canopy in metres")
    exports.add_argument("--occlusion-transect-nhit-range", type=float, nargs=2, metavar=("MIN", "MAX"),
                         default=(1, 100000), help="hit-count colour scale in binary mode (default 1 100000)")
    exports.add_argument("--occlusion-profile-png", type=Path, metavar="PNG",
                         help="vertical profile of filled, occluded and empty voxels (visualization.plot_profile)")
    exports.add_argument("--occlusion-profile-low-threshold", type=float, default=0, metavar="M",
                         help="leave out the lowest metres above ground (low_thresh)")
    exports.add_argument("--occlusion-profile-vert-buffer", type=float, default=0, metavar="M",
                         help="padding above the highest layer (vertBuffer)")
    exports.add_argument("--occlusion-profile-max-percentage", type=float, default=100, metavar="PERCENT",
                         help="x-axis maximum (max_percentage)")
    exports.add_argument("--occlusion-terrain-png", type=Path, metavar="PNG",
                         help="hit DTM, DSM and CHM side by side (visualization.plot_terrain_models)")
    exports.add_argument("--occlusion-export-max-gib", type=float, default=8, metavar="GIB",
                         help="refuse grid, normalised and PLY exports above this uncompressed size (default 8)")
    parser.add_argument("--occlusion-single-return", choices=("auto", "on", "off"), default="auto",
                        help="OccPy's single_return: on traces every echo as its own pulse and refuses multi-return "
                             "data; off keeps pulse grouping and refuses all-zero return fields; auto groups each "
                             "echo by its own return fields (default)")
    parser.add_argument("--occlusion-check-returns-all-files", action="store_true",
                        help="probe every file for its return mode instead of the first, and refuse files that "
                             "disagree (OccPy's check_returns_all_files)")
    parser.add_argument("--voxel", default="0.5", help="occlusion voxel size and COG height-band step in metres (default 0.5)")
    parser.add_argument("--grid-memory-gib", type=float, default=16,
                        help="soft occlusion worker budget in GiB before further GPS-time splitting (default 16, maximum 64)")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args, unknown = parser.parse_known_intermixed_args(argv)
    if args.report is not None and not args.debug:
        parser.error("--report requires --debug")
    if args.output is None and args.trajectory is None and args.report is None and args.scan_positions is None:
        parser.error("the following argument is required: -o/--output")
    if args.debug and args.output is None and args.report is None:
        parser.error("--debug without -o/--output requires --report PATH")

    occlusion_paths = tuple(p for p in (args.occlusion_copc, args.occlusion_cog) if p is not None)
    export_paths = tuple(p for p in (args.occlusion_grids, args.occlusion_normalized_grids, args.occlusion_dtm_out,
                                     args.occlusion_dsm_out, args.occlusion_ply, args.occlusion_transect_png,
                                     args.occlusion_profile_png, args.occlusion_terrain_png) if p is not None)
    report_path = (args.report or args.output.with_suffix(".report.json")) if args.debug else None
    products = ((args.output,) if args.output is not None else ()) + occlusion_paths + export_paths
    threads = None
    error_message = None
    safe_products = False
    safe_report = False
    oom = None
    try:
        clouds = [path.resolve() for path in args.clouds]
        inputs = clouds + [path.resolve() for path in (*(args.trajectory or ()), args.dtm, args.dsm, args.scan_positions)
                           if path is not None]
        resolved_products = tuple(path.resolve() for path in products)
        destinations = resolved_products
        if report_path is not None:
            resolved_report = report_path.resolve()
            _validate_paths((resolved_report,), inputs)
            safe_report = not any(_paths_overlap(resolved_report, product) for product in resolved_products)
            destinations += (resolved_report,)
        _validate_paths(destinations, inputs)
        safe_products = bool(products)
        if unknown:
            raise ValueError(f"Unrecognized arguments: {' '.join(unknown)}")
        if args.scan_positions is not None:
            if not occlusion_paths:
                raise ValueError("--scan-positions requires --occlusion-copc and --occlusion-cog.")
            if args.output is not None or args.trajectory is not None:
                raise ValueError("TLS scans have no moving path: drop -o/--output and --trajectory with --scan-positions.")
            _link_tls(args)
        elif args.scan_ids is not None or args.scan_id_slice is not None:
            raise ValueError("--scan-ids and --scan-id-slice require --scan-positions.")
        if args.output is None and args.trajectory is None and args.scan_positions is None:
            raise ValueError("Specify the trajectory CSV with -o/--output.")
        if len(occlusion_paths) == 1:
            raise ValueError("Occlusion writes both products: give --occlusion-copc and --occlusion-cog.")
        if args.trajectory is not None and not occlusion_paths:
            raise ValueError("A delivered --trajectory is only used for occlusion: add --occlusion-copc and --occlusion-cog.")
        if args.dtm is not None and not occlusion_paths:
            raise ValueError("--dtm requires --occlusion-copc and --occlusion-cog.")
        if args.occlusion_skip_empty and not occlusion_paths:
            raise ValueError("--occlusion-skip-empty requires --occlusion-copc and --occlusion-cog.")
        occlusion_options = (("--dsm", args.dsm is not None), ("--occlusion-extent", args.occlusion_extent is not None),
                             ("--occlusion-lower-threshold", args.occlusion_lower_threshold is not None),
                             ("--occlusion-cleanup-incomplete-pulses", args.occlusion_cleanup_incomplete_pulses),
                             ("OccPy grid, raster and figure outputs", bool(export_paths)),
                             ("--occlusion-single-return", args.occlusion_single_return != "auto"),
                             ("--occlusion-check-returns-all-files", args.occlusion_check_returns_all_files))
        for option, given in occlusion_options:
            if given and not occlusion_paths:
                raise ValueError(f"{option} requires --occlusion-copc and --occlusion-cog.")
        if args.occlusion_lower_threshold is not None and not args.occlusion_lower_threshold >= 0:
            raise ValueError("--occlusion-lower-threshold must be zero or more metres.")
        for option, value in (("--occlusion-dtm-sigma", args.occlusion_dtm_sigma),
                              ("--occlusion-dsm-sigma", args.occlusion_dsm_sigma)):
            if value is not None and not (math.isfinite(value) and value >= 0):
                raise ValueError(f"{option} must be zero or more voxels.")
        if not math.isfinite(args.occlusion_export_max_gib) or args.occlusion_export_max_gib <= 0:
            raise ValueError("--occlusion-export-max-gib must be positive.")
        if args.occlusion_normalize_ground == "dtm" and args.dtm is None:
            raise ValueError("--occlusion-normalize-ground dtm requires --dtm.")
        if args.occlusion_normalize_top == "dsm" and args.dsm is None:
            raise ValueError("--occlusion-normalize-top dsm requires --dsm.")
        if args.occlusion_transect_range is not None and not 0 <= args.occlusion_transect_range[0] < args.occlusion_transect_range[1]:
            raise ValueError("--occlusion-transect-range needs 0 <= START < END.")
        if args.occlusion_transect_mode == "fraction" and args.occlusion_transect_axis != 1:
            print("warning: OccPy's fraction transect mode changes only axis 1; other axes are drawn as binary "
                  "shares with stretched scales.", file=sys.stderr)
        try:
            voxel = float(args.voxel)
        except ValueError:
            voxel = math.nan
        if not math.isfinite(voxel) or not 0.05 <= voxel <= 10:
            raise ValueError("--voxel must be between 0.05 and 10 m.")
        if not math.isfinite(args.grid_memory_gib) or not 0 < args.grid_memory_gib <= 64:
            raise ValueError("--grid-memory-gib must be positive and at most 64.")
        if not args.clouds:
            raise ValueError("Provide at least one LAS/LAZ file.")
        if occlusion_paths and any(map(_is_copc_file, args.clouds)):
            raise ValueError(COPC_OCCLUSION)
        try:
            interval = float(args.interval)
        except ValueError:
            interval = math.nan
        if not math.isfinite(interval) or interval <= 0:
            raise ValueError("--interval must be a positive finite number of seconds.")
        args.voxel, args.interval = voxel, interval
        try:
            requested = int(args.threads) if args.threads is not None else None
        except ValueError:
            requested = 0
        if requested is not None and requested < 1:
            raise ValueError("--threads must be a positive integer.")
        threads = decoding_threads(requested)
    except (OSError, RuntimeError, ValueError, MemoryError) as error:
        error_message = str(error)
        oom = memory_failure(error)

    products = products if safe_products else ()
    report_path = report_path if safe_report else None
    if oom is None:
        try:
            return _process(args, output_locks, resources, threads, error_message, products, report_path,
                            occlusion_paths)
        except Exception as error:
            if not (oom := memory_failure(error)):
                raise
    return _oom_refusal(oom, args, products, report_path, resources, threads)


def _process(args, output_locks, resources, threads, error_message, products, report_path,
             occlusion_paths) -> int:
    exit_code = 2
    safe_products = bool(products)
    safe_report = report_path is not None
    # Initialise native pools before NumPy, SciPy and lazrs are imported. The
    # solver runs after decoding and uses one BLAS thread for stable reductions.
    os.environ["PROJ_NETWORK"] = "OFF"
    os.environ["RAYON_NUM_THREADS"] = str(threads or 1)
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[variable] = "1"

    from laspy.errors import LaspyException
    from lazrs import LazrsError

    from .estimate import STATIC_REFUSAL, detect_platform, estimate
    from .occlusion import TerrainError, open_dtm, prepare_index
    from .output import estimate_quality, refusal, report, write_csv
    from .pulses import CloudInfo, read_pulses
    from .window_jobs import CheckpointStorageError, JobBusy, lock_output

    info = CloudInfo.from_paths(args.clouds)
    pulses = None
    result = None
    data = None
    indexed_clouds = None
    path_inputs = None
    delivered_check = None
    path_warnings = []
    if error_message is None:
        try:
            streamed = None
            with resources.stage("read/time-sort", children=True) as stage:
                work = (report_path or args.output or args.occlusion_copc).resolve().parent
                if occlusion_paths:
                    output_locks.enter_context(lock_output(args.occlusion_copc.resolve()))

                    try:
                            indexed_clouds = prepare_index(args.clouds, args.voxel, args.occlusion_extent)
                    except (OSError, ValueError, LaspyException, StructError, EOFError) as error:
                        raise_if_oom(error)
                        # Let the trajectory reader retain its own refusal codes and messages.
                        indexed_clouds = {"error": str(error)}
                    for raster in (args.dtm, args.dsm):
                        if raster is not None and isinstance(indexed_clouds, tuple) and not indexed_clouds[0].copc:
                            with open_dtm(raster, indexed_clouds[1]):
                                pass
                scan_index = indexed_clouds[0] if isinstance(indexed_clouds, tuple) else None
                all_pulses = not args.sample and args.output is not None
                if all_pulses and args.trajectory is None:
                    from .full_path import try_estimate

                    try:
                        streamed = try_estimate(args.clouds, args.interval, threads, not args.no_platform_check,
                                                work, scan_index)
                    except (OSError, ValueError, LaspyException, LazrsError, StructError, EOFError, OverflowError) as error:
                        raise_if_oom(error)
                    stage["full_window_fit"] = "streamed" if streamed is not None else "standard reader"
                if args.scan_positions is not None:
                    # TLS: no path to fit. Index the scans for occlusion only.
                    if isinstance(indexed_clouds, tuple) and not indexed_clouds[0].copc:
                        indexed_clouds[0].populate()
                elif streamed is None:
                    # The in-memory reader always samples: all pulses are fitted only by the streamed GPS-time
                    # windows, so memory stays bounded for any input size.
                    pulses, _ = read_pulses(args.clouds, full=all_pulses and FULL_IN_MEMORY, info=info,
                                            scratch=work, resources=resources,
                                            scan_index=scan_index, threads=threads)
                else:
                    result, pulses, info = streamed
                stage.update(bytes_read=sum(path.stat().st_size for path in args.clouds),
                             parallel_record_workers=info.read_workers)
            if args.scan_positions is None and not len(pulses):
                raise NoTrajectory("No usable pulses could be reconstructed from the input.")
            evidence = "given"
            with resources.stage("platform check"):
                if streamed is not None:
                    evidence = result.evidence
                elif args.scan_positions is None and (args.trajectory is not None or not args.no_platform_check):
                    platform, evidence = detect_platform(pulses)
                    if platform == "static":
                        raise ValueError(STATIC_REFUSAL.format(evidence=evidence))
            data = {"tool": f"3dtrees_trajectory {__version__}", "files": info.files, "trajectory": "delivered"}
            if streamed is not None:
                with resources.stage("path estimation") as stage:
                    stage["fitted_during"] = "read/time-sort"  # GPS-time windows are fitted while they are read
            if args.output is not None and streamed is None:
                with resources.stage("path estimation", children=True, worker_details=False):
                    try:
                        if any(mode["mode"] == "single" and not mode["has_scan_angle"] and not mode.get("line_pulses")
                               for mode in info.return_modes):
                            raise NoTrajectory("Single returns without scan angle: no usable pulse lines or scan "
                                               "angles in one or more files. Please provide the delivered trajectory file.")
                        angle_files = [mode["index"] for mode in info.return_modes
                                       if mode["mode"] == "single" and mode["has_scan_angle"]]
                        result = estimate(pulses, check_platform=False, interval=args.interval,
                                          angle_files=angle_files, workers=threads)
                        if estimate_quality(result) == "unreliable":
                            if not pulses.has_scan_angle:
                                raise NoTrajectory("Pulse lines miss the fitted path by more than 0.5 m at the "
                                                   "median and there is no usable scan angle.")
                            result = estimate(pulses, check_platform=False, interval=args.interval,
                                              use_lines=False, workers=threads)
                            info.single_return_files = list(range(len(args.clouds)))
                            result.warnings.append("Pulse lines missed the fitted path by more than 0.5 m at the median.")
                        result.evidence = evidence
                        if all_pulses and not FULL_IN_MEMORY:
                            result.warnings.append(
                                "The path was fitted from a sample of pulses: the all-pulse fit streams plain LAS/LAZ "
                                "without a delivered path or a pairing fallback.")
                    except ValueError as error:
                        raise_if_oom(error)
                        if args.trajectory is None:
                            raise
                        result = None
                        path_warnings.append(f"Estimated path: {error}")
                        data["estimated_path_error"] = str(error)
            if result is not None:
                path_warnings = result.warnings
                if safe_report:
                    data = report(info, result, pulses.multi_share)
            if occlusion_paths:
                path_inputs = _occlusion_path(args, result, pulses, resources, info.time_system,
                                              info.crs, info.vertical_crs)
                if not isinstance(path_inputs, dict):
                    delivered_check = path_inputs[3]
            if args.output is not None:
                if result is None:
                    write_empty(args.output)
                else:
                    write_csv(args.output, info, result, delivered_check=delivered_check)
            if safe_report and pulses is not None:
                data["pulse_check"] = {
                    "kept": len(pulses), "multi_return_share": round(pulses.multi_share, 6),
                    "has_scan_angle": pulses.has_scan_angle, "complete_multi_pulses": info.multi_pulses,
                    "incomplete_multi_pulses": info.incomplete_multi_pulses,
                    "out_of_order_records_sampled": info.joined_out_of_order_points,
                    "unpaired_multi_echoes": info.unpaired_multi_echoes,
                    "population_counts_estimated": info.population_counts_estimated,
                    "return_modes": info.return_modes,
                }
        except (NoTrajectory, UnusableTime) as error:
            error_message = _supplementary(str(error))
            exit_code = error.exit_code
        except JobBusy as error:
            safe_products = safe_report = False
            error_message = str(error)
        except TerrainError as error:
            raise_if_oom(error)
            error_message = str(error)
            data = {"occlusion": {"error": error_message}}
        except (OSError, ValueError, LaspyException, LazrsError, StructError, EOFError) as error:
            raise_if_oom(error)
            error_message = str(error) or "The job could not read its input."
    if error_message is None and occlusion_paths:
        pulses = None
        path_quality = estimate_quality(result) if result is not None and args.trajectory is None else None
        try:
            data["occlusion"] = _occlusion(args, path_inputs, resources, info, threads, indexed_clouds,
                                           path_quality, path_warnings)
        except (TerrainError, CheckpointStorageError) as error:
            raise_if_oom(error)
            error_message = str(error)
            data["occlusion"] = {"error": error_message}
        if error_message is None and "error" in data["occlusion"]:
            # Requested occlusion that cannot be computed fails the job (exit 2), so no empty product reaches a
            # downstream tool as if it were a result.
            error_message = f"Occlusion: {data['occlusion']['error']}"
    if error_message is not None:
        print(f"error: {error_message}", file=sys.stderr)
        if safe_report:
            details = {field: data[field] for field in ("occlusion", "pulse_check") if data is not None and field in data}
            data = refusal(info, pulses, error_message) | details
        if safe_products:
            for path in products:
                try:
                    write_empty(path)
                except OSError as error:
                    raise_if_oom(error)
                    print(f"error: cannot publish empty output {path}: {error}", file=sys.stderr)
    if safe_report:
        data["exit_code"] = exit_code if error_message is not None else 0
        data["resources"] = resources.report(threads, info.points_read)
        data["stages"] = resources.stages
        try:
            write_report(report_path, data)
        except OSError as error:
            raise_if_oom(error)
            print(f"error: cannot write report {report_path}: {error}", file=sys.stderr)
            return 2
    if error_message is not None:
        return exit_code
    if result is not None:
        print(f"path ({result.evidence}) via {result.method}: {len(result.fits)} positions -> {args.output}")
        for warning in result.warnings:
            print(f"warning: {warning}", file=sys.stderr)
    if occlusion_paths and "error" not in data["occlusion"]:
        for warning in data["occlusion"].get("warnings", ()):
            print(f"warning: {warning}", file=sys.stderr)
        print(f"occlusion: {data['occlusion']['occluded_share']} of the observed voxels hidden -> "
              f"{args.occlusion_copc}, {args.occlusion_cog}")
    return 0


def _occlusion_path(args, result, pulses, resources, cloud_time_system="none", cloud_crs="local",
                    cloud_vertical="unknown"):
    import numpy as np

    from . import occlusion

    if args.scan_positions is not None:
        return args.stations, None, "stations", None
    if args.trajectory is not None:
        with resources.stage("delivered-path check") as stats:
            try:
                partial = len(args.trajectory) > 1
                delivered = [_delivered_file(occlusion, path, pulses, cloud_time_system, cloud_crs, cloud_vertical,
                                             partial) for path in args.trajectory]
                stats["bytes_read"] = sum(path.stat().st_size for path in args.trajectory)
                if len(delivered) == 1 and _covers_all(delivered[0], pulses):
                    # One path over the whole cloud: traced exactly as before multi-path support.
                    time, xyz, check = delivered[0]
                    check.update(occlusion.delivered_miss(pulses, time, xyz))
                    check.update(path_files=1, coverage=1.0)
                    return time, xyz, "delivered", check
                return _delivered_set(delivered, args.trajectory, pulses)
            except (OSError, ValueError) as error:
                raise_if_oom(error)
                return {"error": _supplementary(str(error) or "The delivered-path check failed.")}
    time = np.array([f.time for f in result.fits], float)
    xyz = np.array([f.xyz for f in result.fits], float).reshape(-1, 3)
    return time, xyz, result.method, None


def _link_tls(args):
    """Link each cloud to its scan position as OccPy does; unlinked scans are skipped with a warning."""
    from .paths import StationSet, link_scans, read_scan_positions

    if args.scan_ids is not None and len(args.scan_ids) != len(args.clouds):
        raise ValueError("--scan-ids needs one id per cloud.")
    positions = read_scan_positions(args.scan_positions)
    kept, stations, names, skipped = link_scans(args.clouds, positions, args.scan_ids, args.scan_id_slice)
    for name in skipped:
        print(f"warning: no scan position for {name}; this scan is skipped.", file=sys.stderr)
    if not kept:
        raise ValueError("No cloud could be linked to a scan position. Check the scan ids.")
    args.clouds = kept
    args.stations = StationSet(stations, names)
    args.skipped_scans = skipped


def _delivered_file(occlusion, path, pulses, cloud_time_system, cloud_crs, cloud_vertical, partial=False):
    """One delivered path read, checked, and aligned to the cloud's CRS and clock, with what was converted."""
    time, xyz = occlusion.read_trajectory(path)
    occlusion.validate_trajectory(time, xyz)
    path_crs, path_vertical = occlusion.read_trajectory_crs(path)
    xyz, crs_warning, crs_converted = occlusion.align_path_crs(xyz, path_crs, path_vertical, cloud_crs, cloud_vertical)
    clock = None
    if len(pulses):
        # Fallback when the clocks don't align: the path's declared clock, converted to the cloud's.
        system, week = occlusion.read_trajectory_clock(path)
        time, clock = occlusion.align_path_clock(time, system, week, cloud_time_system,
                                                 (float(pulses.time.min()), float(pulses.time.max())), partial)
    check = {}
    if clock is not None:
        check["clock_converted"] = clock
    if crs_warning is not None:
        check["crs_warning"] = crs_warning
    if crs_converted is not None:
        check["crs_converted"] = crs_converted
    return time, xyz, check


def _covers_all(delivered, pulses) -> bool:
    from . import paths as multi

    time, xyz, _ = delivered
    if not len(pulses):
        return True
    _, coverage, _ = multi.choose(pulses, [multi.DeliveredPath("path", time, xyz)])
    return coverage == 1.0


def _delivered_set(delivered, names, pulses):
    """Several delivered paths: duplicates collapsed, each pulse segment matched to the path that explains it."""
    from . import paths as multi

    found, warnings, files = [], [], []
    for (time, xyz, check), name in zip(delivered, names):
        candidate = multi.DeliveredPath(Path(name).name, time, xyz)
        entry = {"file": candidate.name, **check}
        twin = next((p for p in found if multi.same_path(p, candidate)), None)
        if twin is not None:
            entry["duplicate_of"] = twin.name
            warnings.append(f"The delivered path {candidate.name} repeats {twin.name}; it is used once.")
        else:
            found.append(candidate)
            if check.get("crs_warning"):
                warnings.append(f"{candidate.name}: {check['crs_warning']}")
            if check.get("clock_converted"):
                clock = check["clock_converted"]
                warnings.append(f"{candidate.name}: times ({clock['from']}) converted to {clock['to']}.")
        files.append(entry)
    segments, coverage, segment_warnings = multi.choose(pulses, found)
    warnings += segment_warnings
    if coverage == 0:
        raise ValueError("The point cloud and path have no overlapping GPS times.")
    if coverage < multi.MIN_PULSE_COVERAGE:
        raise ValueError(f"Only {coverage:.0%} of pulses had a delivered path covering their time.")
    pathset = multi.PathSet(found, segments)
    check = {"files": files, "path_files": len(names), "coverage": round(coverage, 4), "warnings": warnings,
             "segments": [{"file": s.file, "point_source": s.source, "gps_start": s.start, "gps_end": s.end,
                           "pulses_sampled": s.pulses, "path": found[s.path].name if s.path >= 0 else None,
                           "candidates": [found[k].name for k in s.candidates],
                           "miss_m": {found[k].name: m for k, m in s.misses.items()}} for s in segments]}
    check.update(multi.assigned_miss(pulses, pathset))
    return pathset, None, "delivered", check


def _occlusion(args, path_inputs, resources, info, threads, indexed_clouds, path_quality, path_warnings) -> dict:
    """Run the occlusion part; a failure is reported in its section instead of failing the trajectory."""
    from laspy.errors import LaspyException
    from lazrs import LazrsError

    from . import occlusion
    from .window_jobs import CheckpointStorageError

    if isinstance(path_inputs, dict):
        return path_inputs
    time, xyz, method, check = path_inputs
    if isinstance(indexed_clouds, dict):
        return indexed_clouds
    pathset = None
    if xyz is None:  # several delivered paths, or TLS scan stations
        pathset, time = time, None
    if method == "stations":
        blocks = [block for file_blocks in indexed_clouds[0].blocks for block in file_blocks]
        if not blocks:
            return {"error": "The scans have no GPS time to group returns into pulses."}
        pathset = pathset.with_time_range(min(b.time_min for b in blocks), max(b.time_max for b in blocks))
    from . import occpy_exports, return_mode

    exports = None
    if any(getattr(args, name) is not None for name in (
            "occlusion_grids", "occlusion_normalized_grids", "occlusion_dtm_out", "occlusion_dsm_out", "occlusion_ply",
            "occlusion_transect_png", "occlusion_profile_png", "occlusion_terrain_png")):
        start, end = args.occlusion_transect_range or (None, None)
        exports = occpy_exports.Exports(
            grids=args.occlusion_grids, normalized=args.occlusion_normalized_grids, dtm_out=args.occlusion_dtm_out,
            dsm_out=args.occlusion_dsm_out, ply=args.occlusion_ply, transect_png=args.occlusion_transect_png,
            profile_png=args.occlusion_profile_png, terrain_png=args.occlusion_terrain_png,
            dtm_sigma=args.occlusion_dtm_sigma, dsm_sigma=args.occlusion_dsm_sigma,
            norm_ground=args.occlusion_normalize_ground, norm_top=args.occlusion_normalize_top,
            lower_threshold=args.occlusion_lower_threshold or 0.0,
            transect=dict(axis=args.occlusion_transect_axis, start_ind=start, end_ind=end,
                          mode=args.occlusion_transect_mode, vertBuffer=args.occlusion_transect_vert_buffer,
                          nhit_min=args.occlusion_transect_nhit_range[0], nhit_max=args.occlusion_transect_nhit_range[1]),
            profile=dict(low_thresh=args.occlusion_profile_low_threshold,
                         vertBuffer=args.occlusion_profile_vert_buffer,
                         max_percentage=args.occlusion_profile_max_percentage),
            max_bytes=int(args.occlusion_export_max_gib * 2**30))
    single_files = info.single_return_files
    returns = None
    try:
        force, return_warnings, returns = return_mode.resolve(args.clouds, args.occlusion_single_return,
                                                              args.occlusion_check_returns_all_files)
    except (OSError, ValueError) as error:
        raise_if_oom(error)
        return {"error": str(error)}
    if force:
        single_files = list(range(len(args.clouds)))
    path_warnings = [*path_warnings, *return_warnings]
    try:
        result = occlusion.run(
            args.clouds, time, xyz, args.occlusion_copc, args.occlusion_cog, voxel=args.voxel,
            dtm=args.dtm, scratch=args.occlusion_copc.resolve().parent,
            source="stations" if method == "stations" else "delivered" if check else "estimated",
            quality="rough" if method in ("scan_angle", "lines_scan_angle") or info.single_return_files else None,
            path_method=method, path_quality=path_quality, path_warnings=path_warnings,
            delivered_check=check, threads=threads, prepared=indexed_clouds, single_files=single_files,
            budget=int(args.grid_memory_gib * 2**30), resources=resources, pathset=pathset,
            empty=not args.occlusion_skip_empty, collinear=args.occlusion_collinear_sensor,
            plot_dim=args.occlusion_extent, dsm=args.dsm, lower_threshold=args.occlusion_lower_threshold,
            cleanup_incomplete=args.occlusion_cleanup_incomplete_pulses, exports=exports,
        )
        if args.occlusion_single_return != "auto" or args.occlusion_check_returns_all_files:
            result["return_mode"] = returns
        return result
    except (occlusion.TerrainError, CheckpointStorageError):
        raise
    except (OSError, ValueError, ImportError, LaspyException, LazrsError) as error:
        raise_if_oom(error)
        if isinstance(error, OSError) and error.errno in (errno.ENOSPC, errno.EDQUOT):
            raise CheckpointStorageError(f"Occlusion scratch or output storage is full: {error}") from error
        reason = str(error) or "The occlusion step failed."
        if check is not None and isinstance(error, occlusion.PathCoverageError):
            reason = _supplementary(reason)
        return {**({"delivered_path_check": check} if check else {}), "error": reason}


if __name__ == "__main__":
    sys.exit(main())
