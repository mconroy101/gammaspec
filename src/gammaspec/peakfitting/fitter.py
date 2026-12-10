"""Peak fitting for :mod:`gammaspec` spectra.

Fits use weighted least squares with Poisson-like errors
``sqrt(max(count, 1))``. Fitting does not print or plot automatically.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import sqrt
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import curve_fit
from uncertainties import correlated_values, nominal_value, std_dev
from uncertainties import umath

from ..spectrum import Spectrum
from . import models
from .results import FitResult, PeakResult

FloatArray = NDArray[np.float64]
ModelName = Literal[
    "gaussian_poly",
    "gaussian_step_poly",
    "tailed_gaussian_poly",
    "tailed_gaussian_step_poly",
]
WidthMode = Literal["scaled", "independent"]
_FWHM_FACTOR = 2.0 * np.sqrt(2.0 * np.log(2.0))


@dataclass(frozen=True)
class _ParameterSetup:
    """Internal description of the optimizer's flat parameter vector.

    Different model families and width modes have different parameter layouts.
    This object keeps names, initial values, bounds, and semantic indices
    together, so parameter offsets are defined once and reused when extracting
    fit results. It is private implementation detail, not part of the public API.
    """

    names: tuple[str, ...]
    initial: FloatArray
    lower: FloatArray
    upper: FloatArray
    centroid_indices: tuple[int, ...]
    amplitude_indices: tuple[int, ...]
    sigma_indices: tuple[int, ...]
    tail_fraction_index: int | None
    beta_index: int | None
    width_mode: WidthMode


class PeakFitter:
    """Fit one or more peaks in a :class:`~gammaspec.Spectrum`."""

    model_names = models.PEAK_MODEL_NAMES
    width_modes = ("scaled", "independent")

    def __init__(self, *, maxfev: int = 20_000) -> None:
        if maxfev < 1:
            raise ValueError("maxfev must be positive")
        self.maxfev = maxfev

    def fit(
        self,
        spectrum: Spectrum,
        peak_guesses: Sequence[float],
        *,
        bounds: tuple[float, float] | None = None,
        model: ModelName | Literal["all"] = "gaussian_step_poly",
        width_mode: WidthMode = "scaled",
        heights: float | Sequence[float] | None = None,
        fwhm: float | Sequence[float] | None = None,
        x_axis: Literal["channel", "energy"] = "channel",
    ) -> FitResult:
        """Fit the selected model to guessed peaks in a spectrum.

        ``peak_guesses`` and ``bounds`` use the units of ``x_axis``. ``heights``
        and ``fwhm`` supply positive initial guesses only. Scaled widths use
        ``sigma_i = sigma_1 * sqrt(centroid_i / centroid_1)``; independent mode
        fits a separate sigma for each peak.
        """
        self._validate_options(model, width_mode)
        if model == "all":
            return self.fit_all(
                spectrum,
                peak_guesses,
                bounds=bounds,
                width_mode=width_mode,
                heights=heights,
                fwhm=fwhm,
                x_axis=x_axis,
            )[0]

        x, y = self._select_data(spectrum, bounds, x_axis)
        guesses = self._validate_guesses(peak_guesses, x, width_mode)
        height_guesses = self._expand_optional(heights, guesses.size, "heights")
        width_guesses = self._expand_optional(fwhm, guesses.size, "fwhm")
        if width_mode == "scaled" and width_guesses is not None:
            if not np.allclose(width_guesses, width_guesses[0]):
                raise ValueError("scaled width mode accepts one shared fwhm guess")
            width_guesses = np.full(guesses.size, width_guesses[0])

        setup = self._make_setup(
            model, width_mode, guesses, y, height_guesses, width_guesses, x
        )
        degrees_of_freedom = x.size - setup.initial.size
        if degrees_of_freedom <= 0:
            raise ValueError(
                f"fit has {x.size} data points and {setup.initial.size} parameters; "
                "need more points than parameters"
            )

        fit_function = models.make_peak_model(
            model, guesses.size, width_mode=width_mode
        )
        errors = np.sqrt(np.maximum(y, 1.0))
        fitted_parameters, covariance = curve_fit(
            fit_function,
            x,
            y,
            p0=setup.initial,
            sigma=errors,
            absolute_sigma=True,
            bounds=(setup.lower, setup.upper),
            maxfev=self.maxfev,
        )
        fitted_y = np.asarray(fit_function(x, *fitted_parameters), dtype=float)
        chi_square = float(np.sum(((y - fitted_y) / errors) ** 2))
        covariance = np.asarray(covariance, dtype=float)
        parameter_errors = np.sqrt(np.maximum(np.diag(covariance), 0.0))

        return FitResult(
            model=model,
            parameters=dict(zip(setup.names, map(float, fitted_parameters))),
            parameter_errors=dict(zip(setup.names, map(float, parameter_errors))),
            covariance=covariance,
            chi_square=chi_square,
            reduced_chi_square=chi_square / degrees_of_freedom,
            degrees_of_freedom=degrees_of_freedom,
            peaks=self._make_peak_results(fitted_parameters, covariance, setup),
            x=x.copy(),
            y=y.copy(),
            fitted_y=fitted_y,
            x_axis=x_axis,
        )

    def fit_all(
        self,
        spectrum: Spectrum,
        peak_guesses: Sequence[float],
        *,
        bounds: tuple[float, float] | None = None,
        width_mode: WidthMode = "scaled",
        heights: float | Sequence[float] | None = None,
        fwhm: float | Sequence[float] | None = None,
        x_axis: Literal["channel", "energy"] = "channel",
    ) -> tuple[FitResult, ...]:
        """Fit each model family and sort successful fits by reduced chi-square."""
        self._validate_options("all", width_mode)
        results: list[FitResult] = []
        failures: list[Exception] = []
        for name in self.model_names:
            try:
                results.append(
                    self.fit(
                        spectrum,
                        peak_guesses,
                        bounds=bounds,
                        model=name,
                        width_mode=width_mode,
                        heights=heights,
                        fwhm=fwhm,
                        x_axis=x_axis,
                    )
                )
            except (RuntimeError, ValueError, FloatingPointError) as exc:
                failures.append(exc)
        if not results:
            detail = str(failures[-1]) if failures else "no models were attempted"
            raise RuntimeError(f"all peak-fit models failed; last error: {detail}")
        return tuple(sorted(results, key=lambda result: result.reduced_chi_square))

    @staticmethod
    def _validate_options(model: str, width_mode: str) -> None:
        if model != "all" and model not in models.PEAK_MODEL_NAMES:
            raise ValueError(
                f"unknown model {model!r}; choose from {models.PEAK_MODEL_NAMES} or 'all'"
            )
        if width_mode not in ("scaled", "independent"):
            raise ValueError("width_mode must be 'scaled' or 'independent'")

    @staticmethod
    def _select_data(
        spectrum: Spectrum,
        bounds: tuple[float, float] | None,
        x_axis: Literal["channel", "energy"],
    ) -> tuple[FloatArray, FloatArray]:
        if x_axis == "channel":
            x = np.asarray(spectrum.channels, dtype=float)
        elif x_axis == "energy":
            x = np.asarray(spectrum.energies, dtype=float)
        else:
            raise ValueError("x_axis must be 'channel' or 'energy'")
        y = np.asarray(spectrum.counts, dtype=float)
        print(len(x), len(y))
        if (
            x.ndim != 1
            or x.shape != y.shape
            or not np.all(np.isfinite(x))
            or not np.all(np.isfinite(y))
        ):
            raise ValueError(
                "spectrum x values and counts must be finite, matching 1D arrays"
            )
        if np.any(y < 0):
            raise ValueError("spectrum counts cannot be negative for Poisson weighting")
        if bounds is None:
            mask = np.ones(x.size, dtype=bool)
        else:
            if len(bounds) != 2 or not np.all(np.isfinite(bounds)):
                raise ValueError("bounds must be a finite (lower, upper) pair")
            lower, upper = sorted((float(bounds[0]), float(bounds[1])))
            mask = (x >= lower) & (x <= upper)
        x_fit, y_fit = x[mask], y[mask]
        if x_fit.size == 0:
            raise ValueError("fit bounds select no spectrum bins")
        return x_fit, y_fit

    @staticmethod
    def _validate_guesses(
        peak_guesses: Sequence[float], x: FloatArray, width_mode: str
    ) -> FloatArray:
        guesses = np.asarray(peak_guesses, dtype=float)
        if guesses.ndim != 1 or guesses.size == 0 or not np.all(np.isfinite(guesses)):
            raise ValueError(
                "peak_guesses must be a non-empty sequence of finite x values"
            )
        if np.any((guesses < np.min(x)) | (guesses > np.max(x))):
            raise ValueError("every peak guess must lie within the selected fit range")
        if np.unique(guesses).size != guesses.size:
            raise ValueError("peak_guesses must not contain duplicates")
        if width_mode == "scaled" and np.any(guesses <= 0):
            raise ValueError("scaled widths require positive peak guesses")
        return guesses

    @staticmethod
    def _expand_optional(
        values: float | Sequence[float] | None, count: int, name: str
    ) -> FloatArray | None:
        if values is None:
            return None
        array = np.asarray(values, dtype=float)
        if array.ndim == 0:
            array = np.full(count, float(array))
        if array.shape != (count,) or not np.all(np.isfinite(array)):
            raise ValueError(
                f"{name} must be a finite scalar or contain one value per peak"
            )
        if np.any(array <= 0):
            raise ValueError(f"{name} values must be positive")
        return array

    @staticmethod
    def _make_setup(
        model: str,
        width_mode: WidthMode,
        centroids: FloatArray,
        y: FloatArray,
        heights: FloatArray | None,
        fwhm: FloatArray | None,
        x: FloatArray,
    ) -> _ParameterSetup:
        with_step = model in ("gaussian_step_poly", "tailed_gaussian_step_poly")
        with_tail = model in ("tailed_gaussian_poly", "tailed_gaussian_step_poly")
        x_low, x_high = float(np.min(x)), float(np.max(x))
        centroid_lower = max(x_low, 1e-8) if width_mode == "scaled" else x_low
        nearest = np.abs(x[:, None] - centroids[None, :]).argmin(axis=0)
        baseline = float(np.percentile(y, 20))
        amplitudes = (
            np.maximum(y[nearest] - baseline, 1.0) if heights is None else heights
        )
        sigma_guesses = (
            np.full(centroids.size, 2.0 / _FWHM_FACTOR)
            if fwhm is None
            else fwhm / _FWHM_FACTOR
        )

        names = [
            "background_quadratic",
            "background_linear",
            "background_constant",
        ]
        initial = [0.0, 0.0, max(float(np.min(y)), 0.0)]
        lower = [-np.inf, -np.inf, -np.inf]
        upper = [np.inf, np.inf, np.inf]
        centroid_indices: list[int] = []
        amplitude_indices: list[int] = []
        sigma_indices: list[int] = []
        tail_fraction_index: int | None = None
        beta_index: int | None = None

        def add(name: str, value: float, low: float, high: float) -> int:
            index = len(initial)
            names.append(name)
            initial.append(float(value))
            lower.append(float(low))
            upper.append(float(high))
            return index

        if with_step:
            add("step_scale", 0.1, 0.0, np.inf)
        if with_tail:
            tail_fraction_index = add("tail_fraction_percent", 5.0, 0.0, 50.0)
            beta_index = add(
                "tail_beta", max(float(sigma_guesses[0]), 1.0), 1e-8, np.inf
            )
        if width_mode == "scaled":
            sigma_indices.append(
                add("sigma_reference", float(sigma_guesses[0]), 1e-8, np.inf)
            )

        for i, (centroid, amplitude, sigma_guess) in enumerate(
            zip(centroids, amplitudes, sigma_guesses), 1
        ):
            if width_mode == "independent":
                sigma_indices.append(
                    add(f"sigma_{i}", float(sigma_guess), 1e-8, np.inf)
                )
            centroid_indices.append(
                add(f"centroid_{i}", float(centroid), centroid_lower, x_high)
            )
            amplitude_indices.append(add(f"amplitude_{i}", float(amplitude), 0.0, np.inf))

        return _ParameterSetup(
            names=tuple(names),
            initial=np.asarray(initial, dtype=float),
            lower=np.asarray(lower, dtype=float),
            upper=np.asarray(upper, dtype=float),
            centroid_indices=tuple(centroid_indices),
            amplitude_indices=tuple(amplitude_indices),
            sigma_indices=tuple(sigma_indices),
            tail_fraction_index=tail_fraction_index,
            beta_index=beta_index,
            width_mode=width_mode,
        )

    @staticmethod
    def _make_peak_results(
        parameters: FloatArray,
        covariance: FloatArray,
        setup: _ParameterSetup,
    ) -> tuple[PeakResult, ...]:
        """Propagate the full parameter covariance using ``uncertainties``."""
        uncertain = correlated_values(parameters.tolist(), covariance)
        peaks: list[PeakResult] = []
        for i, (centroid_index, amplitude_index) in enumerate(
            zip(setup.centroid_indices, setup.amplitude_indices)
        ):
            centroid = uncertain[centroid_index]
            amplitude = uncertain[amplitude_index]
            if setup.width_mode == "scaled":
                reference_sigma = uncertain[setup.sigma_indices[0]]
                if i == 0:
                    sigma = reference_sigma
                else:
                    reference_centroid = uncertain[setup.centroid_indices[0]]
                    sigma = reference_sigma * umath.sqrt(
                        centroid / reference_centroid
                    )
            else:
                sigma = uncertain[setup.sigma_indices[i]]

            fwhm = _FWHM_FACTOR * sigma
            if setup.tail_fraction_index is None:
                area = amplitude * sigma * sqrt(2.0 * np.pi)
            else:
                assert setup.beta_index is not None
                fraction = uncertain[setup.tail_fraction_index] / 100.0
                beta = uncertain[setup.beta_index]
                area = (
                    amplitude * (1.0 - fraction) * sigma * sqrt(2.0 * np.pi)
                    + amplitude
                    * fraction
                    * 2.0
                    * beta
                    * umath.exp(-(sigma**2) / (2.0 * beta**2))
                )

            peaks.append(
                PeakResult(
                    centroid=float(nominal_value(centroid)),
                    centroid_error=float(std_dev(centroid)),
                    sigma=float(nominal_value(sigma)),
                    sigma_error=float(std_dev(sigma)),
                    fwhm=float(nominal_value(fwhm)),
                    fwhm_error=float(std_dev(fwhm)),
                    amplitude=float(nominal_value(amplitude)),
                    amplitude_error=float(std_dev(amplitude)),
                    area=float(nominal_value(area)),
                    area_error=float(std_dev(area)),
                )
            )
        return tuple(peaks)


__all__ = ["PeakFitter", "ModelName", "WidthMode"]
