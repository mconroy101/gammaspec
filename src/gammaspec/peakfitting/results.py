"""Structured results returned by gamma-spectrum peak fitting."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class PeakResult:
    """Fitted and derived quantities for one peak."""

    centroid: float
    centroid_error: float
    sigma: float
    sigma_error: float
    fwhm: float
    fwhm_error: float
    amplitude: float
    amplitude_error: float
    area: float
    area_error: float


@dataclass(frozen=True)
class FitResult:
    """Complete fit output, including parameter-level and peak-level results."""

    model: str
    parameters: Mapping[str, float]
    parameter_errors: Mapping[str, float]
    covariance: FloatArray
    chi_square: float
    reduced_chi_square: float
    degrees_of_freedom: int
    peaks: tuple[PeakResult, ...]
    x: FloatArray
    y: FloatArray
    fitted_y: FloatArray
    x_axis: str


__all__ = ["PeakResult", "FitResult"]
