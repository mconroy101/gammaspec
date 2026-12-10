"""Plot peak-fit results without displaying figures automatically.

Place this module in ``gammaspec/peakfitting/plotting.py`` (or the equivalent
fitting subpackage). Plotting is deliberately separate from fitting.
"""

from __future__ import annotations

from typing import Literal

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from numpy.typing import NDArray

from . import models
from .results import FitResult

FloatArray = NDArray[np.float64]
PlotMode = Literal["total", "components"]


def plot_fit(
    result: FitResult,
    *,
    ax: Axes | None = None,
    mode: PlotMode = "total",
    show_data: bool = True,
    n_points: int = 500,
) -> Axes:
    """Plot a fitted spectrum, optionally separating its model components.

    Parameters
    ----------
    result:
        Result returned by ``PeakFitter.fit``.
    ax:
        Existing Matplotlib axes to draw on. If omitted, a new figure and axes
        are created. The axes are returned in either case; this function never
        calls ``show()``.
    mode:
        ``"total"`` draws the data and complete fit. ``"components"`` also
        draws the polynomial background and each peak's Gaussian, tail, and
        step contributions as applicable. Component curves are overlaid, not
        stacked.
    show_data:
        If true, plot the observed fit-range data with Poisson-like error bars.
    n_points:
        Number of x values used to draw smooth model curves.

    Returns
    -------
    matplotlib.axes.Axes
        The supplied axes, or the newly created axes.
    """
    if mode not in ("total", "components"):
        raise ValueError("mode must be 'total' or 'components'")
    if not isinstance(n_points, int) or n_points < 2:
        raise ValueError("n_points must be an integer greater than one")
    if result.x.size == 0 or result.x.shape != result.y.shape:
        raise ValueError("fit result must contain matching, non-empty x and y data")
    if len(result.peaks) == 0:
        raise ValueError("fit result must contain at least one peak")

    if ax is None:
        _, ax = plt.subplots(figsize=(7, 5))

    x_data = np.asarray(result.x, dtype=float)
    y_data = np.asarray(result.y, dtype=float)
    order = np.argsort(x_data)
    x_data, y_data = x_data[order], y_data[order]
    x_curve = np.linspace(float(x_data[0]), float(x_data[-1]), n_points)

    if show_data:
        ax.errorbar(
            x_data,
            y_data,
            yerr=np.sqrt(np.maximum(y_data, 0.0)),
            fmt=".",
            color="black",
            markersize=4,
            capsize=2,
            linestyle="none",
            label="Data",
            zorder=3,
        )

    components = _evaluate_components(result, x_curve)
    total = np.sum(np.stack(tuple(components.values())), axis=0)
    ax.plot(
        x_curve,
        total,
        color="tab:red",
        linewidth=2,
        label=f"Total fit (reduced $\\chi^2$ = {result.reduced_chi_square:.3g})",
        zorder=2,
    )

    if mode == "components":
        palette = {
            "background": "tab:green",
            "gaussian": "tab:blue",
            "tail": "tab:orange",
            "step": "tab:purple",
        }
        for name, values in components.items():
            kind = name.split(":", maxsplit=1)[0]
            ax.plot(
                x_curve,
                values,
                linestyle="--" if kind in ["gaussian", "tail"] else ":",
                linewidth=1.6,
                color=palette[kind],
                label=name.split(":", maxsplit=1)[1],
            )

    ax.set_xlabel("Energy" if result.x_axis == "energy" else "Channel")
    ax.set_ylabel("Counts / bin")
    ax.legend(frameon=False)
    return ax


def _evaluate_components(result: FitResult, x: FloatArray) -> dict[str, FloatArray]:
    """Evaluate background and peak contributions from a ``FitResult``."""
    parameters = result.parameters
    first_centroid = result.peaks[0].centroid
    background = models.polynomial_background(
        x,
        first_centroid,
        parameters["background_quadratic"],
        parameters["background_linear"],
        parameters["background_constant"],
    )
    components: dict[str, FloatArray] = {"background:Polynomial": background}

    with_tail = result.model in ("tailed_gaussian_poly", "tailed_gaussian_step_poly")
    with_step = result.model in ("gaussian_step_poly", "tailed_gaussian_step_poly")
    tail_fraction = (
        parameters["tail_fraction_percent"] / 100.0 if with_tail else 0.0
    )
    step_scale = parameters["step_scale"] if with_step else 0.0

    for index, peak in enumerate(result.peaks, start=1):
        prefix = f"Peak {index}"
        if with_tail:
            components[f"gaussian:{prefix} Gaussian"] = models.gaussian(
                x, peak.centroid, peak.sigma, peak.amplitude * (1.0 - tail_fraction)
            )
            components[f"tail:{prefix} Low-energy tail"] = models.tail(
                x,
                peak.centroid,
                peak.sigma,
                peak.amplitude * tail_fraction,
                parameters["tail_beta"],
            )
        else:
            components[f"gaussian:{prefix} Gaussian"] = models.gaussian(
                x, peak.centroid, peak.sigma, peak.amplitude
            )

        if with_step:
            components[f"step:{prefix} Step"] = models.step(
                x, peak.centroid, peak.sigma, peak.amplitude, step_scale
            )

    return components


__all__ = ["PlotMode", "plot_fit"]
