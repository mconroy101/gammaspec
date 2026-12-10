from typing import Any

import numpy as np

from .spectrum import Spectrum


def plot_spectrum(
    spectrum: Spectrum,
    ax: Any = None,
    *,
    color: str | None = None,
    label: str | None = None,
) -> Any:
    """Draw a spectrum on an existing Axes, or create one if omitted."""
    if ax is None:
        import matplotlib.pyplot as plt

        _, ax = plt.subplots()

    intercept, slope = spectrum.calibration
    edges = intercept + slope * (np.arange(spectrum.counts.size + 1) - 0.5)
    counts = spectrum.counts
    if slope < 0:
        edges = edges[::-1]
        counts = counts[::-1]

    ax.stairs(counts, edges, color=color, label=label)
    return ax