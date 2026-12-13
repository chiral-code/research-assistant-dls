"""Read two-column correlogram exports (tau, g2) from messy text."""

from __future__ import annotations

import re

import numpy as np

TAU_UNITS = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9}


def parse_correlogram(text: str, tau_unit: str = "us", g2_minus_one: bool = False):
    """Parse text with tau in column 1 and g2 (or g2 - 1) in column 2.

    Header lines, blank lines and rows that are not numeric are skipped.
    Comma, tab, semicolon and whitespace delimiters all work. A decimal comma
    is not supported (convert it first).

    Returns (tau_s, g2) as float arrays sorted by tau.
    """
    if tau_unit not in TAU_UNITS:
        raise ValueError(f"tau_unit must be one of {list(TAU_UNITS)}")
    rows = []
    for line in text.splitlines():
        parts = [p for p in re.split(r"[,\t; ]+", line.strip()) if p]
        if len(parts) < 2:
            continue
        try:
            rows.append((float(parts[0]), float(parts[1])))
        except ValueError:
            continue
    if len(rows) < 10:
        raise ValueError(f"Found only {len(rows)} numeric rows; need at least 10.")
    arr = np.array(sorted(rows))
    tau = arr[:, 0] * TAU_UNITS[tau_unit]
    g2 = arr[:, 1] + (1.0 if g2_minus_one else 0.0)
    keep = tau > 0
    return tau[keep], g2[keep]
