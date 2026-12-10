"""OccPy's single_return and check_returns_all_files (OccPy 0.3.0, MIT, Daniel Kuekenbrink).

OccPy resolves one return mode for the whole dataset before tracing: from the LAS header when its
``number_of_points_by_return`` adds up to the point count, otherwise by scanning the return fields
(``pulse_util.detect_return_mode``). Only the first file is probed unless ``check_returns_all_files`` is set.
An explicit ``single_return`` is validated against the probe (``OccPy.check_multi_return_handling``).

The tracer here groups every echo by its own return fields, so the switches change no voxel: ``on`` traces every
echo as its own pulse (OccPy's single-return mode) after the same checks, ``off`` keeps pulse grouping, and the
probe's refusals and warnings are OccPy's.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

MULTI, SINGLE, DEGENERATE_ZERO = "multi", "single", "degenerate_zero"


def _from_header(header):
    counts = np.asarray(getattr(header, "number_of_points_by_return", []), dtype=np.int64)
    total = int(getattr(header, "point_count", 0))
    if counts.size == 0 or total <= 0:
        return None
    counted = int(counts.sum())
    if counted == 0 or counted != total:
        return None
    if int(counts[1:].sum()) > 0:
        return MULTI, "header"
    return SINGLE, "header"


def detect(path: Path, chunk: int = 10_000_000) -> tuple[str, str]:
    """OccPy pulse_util.detect_return_mode: (mode, source)."""
    import laspy

    with laspy.open(path) as reader:
        found = _from_header(reader.header)
        if found is not None:
            return found
        max_return = max_returns = inspected = 0
        for points in reader.chunk_iterator(chunk):
            if not len(points):
                continue
            max_return = max(max_return, int(np.asarray(points.return_number).max()))
            max_returns = max(max_returns, int(np.asarray(points.number_of_returns).max()))
            inspected += len(points)
            if max_return > 1 or max_returns > 1:
                return MULTI, "scan"
    if inspected == 0:
        raise ValueError(f"{Path(path).name} contains no points, cannot determine the return mode.")
    if max_return == 0 and max_returns == 0:
        return DEGENERATE_ZERO, "scan"
    return SINGLE, "scan"


def resolve(paths: list[Path], single_return: str, check_all: bool) -> tuple[bool | None, list[str], dict]:
    """OccPy check_multi_return_handling. Returns (force single-return tracing, warnings, report); raises
    ValueError where OccPy refuses. ``single_return`` is auto, on or off."""
    if single_return == "auto" and not check_all:
        return None, [], {"single_return": "auto"}
    probes = paths if check_all else paths[:1]
    results = [(Path(p).name, *detect(p)) for p in probes]
    modes = {mode for _, mode, _ in results}
    report = {"single_return": single_return, "probed_files": [name for name, _, _ in results],
              "return_modes": {name: mode for name, mode, _ in results},
              "sources": {name: source for name, _, source in results}}
    if len(modes) > 1:
        summary = ", ".join(f"{name}={mode}" for name, mode, _ in results)
        raise ValueError(f"Input files disagree on the return mode ({summary}). Process them in separate runs, "
                         "or fix the acquisition metadata.")
    mode = results[0][1]
    warnings = []
    if mode == DEGENERATE_ZERO:
        warnings.append("return_number and number_of_returns are 0 for every echo; the data is processed as "
                        "single-return.")
        if single_return == "off":
            raise ValueError("--occlusion-single-return off, but the return-number fields are 0 everywhere, so "
                             "echoes cannot be grouped into pulses. Use auto or on, or repair the return fields.")
    if single_return == "auto":
        return None, warnings, report
    if single_return == "on" and mode == MULTI:
        raise ValueError("--occlusion-single-return on, but the data contains multiple returns per pulse; every "
                         "echo would be traced as an independent pulse.")
    if single_return == "off" and mode != MULTI:
        warnings.append("--occlusion-single-return off, but the data contains only single returns. The result is "
                        "unaffected.")
    return single_return == "on", warnings, report
