"""Strict spatial spot and expression alignment."""

import numpy as np
import pandas as pd


def align_spots(expression, coordinates, *, x="x", y="y"):
    """Align cell/spot-by-feature expression and coordinates by exact ID.

    Return aligned expression, coordinates and coverage counts. No position-
    based matching or automatic suffix removal is attempted.
    """
    if not expression.index.is_unique or not coordinates.index.is_unique:
        raise ValueError("Spot IDs must be unique; resolve sample prefixes upstream")
    shared = expression.index.intersection(coordinates.index, sort=False)
    if len(shared) == 0:
        raise ValueError("No shared spot keys")
    xy = coordinates.loc[shared, [x, y]]
    if not np.isfinite(xy.to_numpy(dtype=float)).all():
        raise ValueError("Coordinates must be finite")
    qc = {"expression_spots": len(expression), "coordinate_spots": len(coordinates),
          "matched_spots": len(shared)}
    return expression.loc[shared], xy, qc
