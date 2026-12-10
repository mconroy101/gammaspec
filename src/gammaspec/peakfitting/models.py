"""Peak and background models for :mod:`gammaspec.fitting`.

Peak amplitudes are peak heights. Each model supports either shared,
energy-scaled widths or independent widths.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import erfc

FloatArray = NDArray[np.float64]
PeakModelName = Literal[
    "gaussian_poly",
    "gaussian_step_poly",
    "tailed_gaussian_poly",
    "tailed_gaussian_step_poly",
]
WidthMode = Literal["scaled", "independent"]
PEAK_MODEL_NAMES: tuple[str, ...] = (
    "gaussian_poly",
    "gaussian_step_poly",
    "tailed_gaussian_poly",
    "tailed_gaussian_step_poly",
)


def gaussian(
    x: ArrayLike, centroid: float, sigma: float, amplitude: float
) -> FloatArray:
    """Evaluate a Gaussian; ``amplitude`` is the peak height."""
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    x_array = np.asarray(x, dtype=float)
    return amplitude * np.exp(-0.5 * ((x_array - centroid) / sigma) ** 2)


def tail(
    x: ArrayLike, centroid: float, sigma: float, amplitude: float, beta: float
) -> FloatArray:
    """Evaluate the legacy low-energy exponential tail component."""
    if sigma <= 0 or beta <= 0:
        raise ValueError("sigma and beta must be positive")
    x_array = np.asarray(x, dtype=float)
    z = (x_array - centroid) / (np.sqrt(2.0) * sigma) + sigma / (
        np.sqrt(2.0) * beta
    )
    return amplitude * np.exp((x_array - centroid) / beta) * erfc(z)


def polynomial_background(
    x: ArrayLike,
    reference: float,
    quadratic: float,
    linear: float,
    constant: float,
) -> FloatArray:
    """Evaluate a quadratic background centered on ``reference``."""
    dx = np.asarray(x, dtype=float) - reference
    return quadratic * dx**2 + linear * dx + constant


def step(
    x: ArrayLike,
    centroid: float,
    sigma: float,
    amplitude: float,
    step_scale: float,
) -> FloatArray:
    """Evaluate an error-function step beneath a photopeak."""
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    return step_scale * amplitude * erfc(
        (np.asarray(x, dtype=float) - centroid) / (np.sqrt(2.0) * sigma)
    )


def evaluate_peak_model(
    x: ArrayLike,
    parameters: tuple[float, ...] | list[float] | NDArray[np.float64],
    *,
    model: PeakModelName | str,
    n_peaks: int,
    width_mode: WidthMode | str = "scaled",
) -> FloatArray:
    """Evaluate a model from the fitter's flat parameter vector.

    Parameters are ordered as background coefficients; optional step scale;
    optional tail fraction (percent) and beta; then either a shared reference
    sigma followed by ``(centroid, amplitude)`` pairs, or
    ``(sigma, centroid, amplitude)`` triples for independent widths.
    """
    if model not in PEAK_MODEL_NAMES:
        raise ValueError(f"unknown peak model {model!r}")
    if width_mode not in ("scaled", "independent"):
        raise ValueError("width_mode must be 'scaled' or 'independent'")
    if n_peaks < 1:
        raise ValueError("n_peaks must be positive")

    values = np.asarray(parameters, dtype=float)
    cursor = 3
    quadratic, linear, constant = values[:3]
    with_step = model in ("gaussian_step_poly", "tailed_gaussian_step_poly")
    with_tail = model in ("tailed_gaussian_poly", "tailed_gaussian_step_poly")

    step_scale = values[cursor] if with_step else 0.0
    cursor += int(with_step)
    if with_tail:
        tail_fraction = values[cursor] / 100.0
        beta = values[cursor + 1]
        cursor += 2
        if not 0.0 <= tail_fraction <= 0.5:
            raise ValueError("tail fraction must be between 0 and 50 percent")
    else:
        tail_fraction, beta = 0.0, 1.0

    if width_mode == "scaled":
        reference_sigma = values[cursor]
        cursor += 1
        peak_parameters = values[cursor:]
        if peak_parameters.size != 2 * n_peaks:
            raise ValueError("parameter vector has the wrong size for scaled widths")
        centroids = peak_parameters[::2]
        amplitudes = peak_parameters[1::2]
        if centroids[0] <= 0 or np.any(centroids <= 0):
            raise ValueError("centroids must be positive for scaled widths")
        sigmas = reference_sigma * np.sqrt(centroids / centroids[0])
    else:
        peak_parameters = values[cursor:]
        if peak_parameters.size != 3 * n_peaks:
            raise ValueError(
                "parameter vector has the wrong size for independent widths"
            )
        sigmas = peak_parameters[::3]
        centroids = peak_parameters[1::3]
        amplitudes = peak_parameters[2::3]

    x_array = np.asarray(x, dtype=float)
    result = polynomial_background(
        x_array,
        float(centroids[0]),
        float(quadratic),
        float(linear),
        float(constant),
    )
    for centroid, sigma, amplitude in zip(centroids, sigmas, amplitudes):
        centroid = float(centroid)
        sigma = float(sigma)
        amplitude = float(amplitude)
        if with_tail:
            result = result + gaussian(
                x_array, centroid, sigma, amplitude * (1.0 - tail_fraction)
            )
            result = result + tail(
                x_array, centroid, sigma, amplitude * tail_fraction, float(beta)
            )
        else:
            result = result + gaussian(x_array, centroid, sigma, amplitude)
        if with_step:
            result = result + step(
                x_array, centroid, sigma, amplitude, float(step_scale)
            )
    return np.asarray(result, dtype=float)


def make_peak_model(
    model: PeakModelName | str,
    n_peaks: int,
    *,
    width_mode: WidthMode | str = "scaled",
):
    """Build a ``curve_fit``-compatible callable for one model configuration."""
    if model not in PEAK_MODEL_NAMES:
        raise ValueError(f"unknown model {model!r}; choose from {PEAK_MODEL_NAMES}")
    if width_mode not in ("scaled", "independent"):
        raise ValueError("width_mode must be 'scaled' or 'independent'")
    if not isinstance(n_peaks, int) or n_peaks < 1:
        raise ValueError("n_peaks must be a positive integer")

    def fit_function(x: ArrayLike, *parameters: float) -> FloatArray:
        return evaluate_peak_model(
            x, parameters, model=model, n_peaks=n_peaks, width_mode=width_mode
        )

    fit_function.__name__ = f"{model}_{width_mode}"
    return fit_function


__all__ = [
    "PeakModelName",
    "WidthMode",
    "PEAK_MODEL_NAMES",
    "gaussian",
    "tail",
    "polynomial_background",
    "step",
    "evaluate_peak_model",
    "make_peak_model",
]
