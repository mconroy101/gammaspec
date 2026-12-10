from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass
class Spectrum:
    """A one-dimensional spectrum with a linear channel-to-energy calibration.

    Calibration is stored as (intercept, slope), so
    energy = intercept + slope * channel.
    """

    counts: np.ndarray
    calibration: tuple[float, float] = (0.0, 1.0)
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        counts = np.asarray(self.counts)
        if counts.ndim != 1:
            raise ValueError("counts must be a one-dimensional array")
        if counts.size == 0:
            raise ValueError("counts must not be empty")
        if not np.issubdtype(counts.dtype, np.number):
            raise TypeError("counts must contain numeric values")

        self.counts = counts.copy()
        print(len(self.counts), len(np.arange(0, len(counts), 1)))
        if len(self.calibration) != 2:
            raise ValueError("calibration must be (intercept, slope)")
        self.calibration = (float(self.calibration[0]), float(self.calibration[1]))
        self.metadata = dict(self.metadata)

    @property
    def channels(self) -> np.ndarray:
        """Channel centers, numbered from zero."""
        return np.arange(0, self.counts.size, 1, dtype=float)

    @property
    def energies(self) -> np.ndarray:
        """Energy at each channel center, in the calibration's energy unit."""
        intercept, slope = self.calibration
        return intercept + slope * self.channels

    def rebin(self, factor: int = 2) -> "Spectrum":
        """Return a new spectrum formed by summing adjacent bins.

        The number of bins must be divisible by `factor`, so no counts are lost
        and every rebinned bin has the same width.
        """
        if not isinstance(factor, int) or factor < 1:
            raise ValueError("factor must be a positive integer")
        if self.counts.size % factor:
            raise ValueError("number of bins must be divisible by factor")

        rebinned_counts = self.counts.reshape(-1, factor).sum(axis=1)
        intercept, slope = self.calibration
        rebinned_calibration = (
            intercept + slope * (factor - 1) / 2,
            slope * factor,
        )
        return Spectrum(
            counts=rebinned_counts,
            calibration=rebinned_calibration,
            metadata=self.metadata,
        )