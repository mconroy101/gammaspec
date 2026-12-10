from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .results import FitResult


def peaks_to_polars(result: FitResult, columns: list = ["model", "centroid", "centroid_error", "fwhm", "fwhm_error", "area", "area_error", "reduced_chi_square"]):
    """Return one Polars row per fitted peak, with fit-level metrics repeated."""
    import polars as pl

    rows = [
        {
            "model": result.model,
            "x_axis": result.x_axis,
            "peak_index": i + 1,
            "centroid": peak.centroid,
            "centroid_error": peak.centroid_error,
            "sigma": peak.sigma,
            "sigma_error": peak.sigma_error,
            "fwhm": peak.fwhm,
            "fwhm_error": peak.fwhm_error,
            "amplitude": peak.amplitude,
            "amplitude_error": peak.amplitude_error,
            "area": peak.area,
            "area_error": peak.area_error,
            "chi_square": result.chi_square,
            "reduced_chi_square": result.reduced_chi_square,
            "degrees_of_freedom": result.degrees_of_freedom,
        }
        for i, peak in enumerate(result.peaks)
    ]
    return pl.DataFrame(rows)


def parameters_to_polars(result: FitResult):
    """Return fitted optimizer parameters and their standard errors as rows."""
    import polars as pl

    rows = [
        {
            "parameter": name,
            "value": value,
            "standard_error": result.parameter_errors.get(name),
        }
        for name, value in result.parameters.items()
    ]
    return pl.DataFrame(rows)

def peaks_to_pandas(result: FitResult):
    """Return one Pandas row per fitted peak, with fit-level metrics repeated."""
    import pandas as pd

    rows = [
        {
            "model": result.model,
            "x_axis": result.x_axis,
            "peak_index": i + 1,
            "centroid": peak.centroid,
            "centroid_error": peak.centroid_error,
            "sigma": peak.sigma,
            "sigma_error": peak.sigma_error,
            "fwhm": peak.fwhm,
            "fwhm_error": peak.fwhm_error,
            "amplitude": peak.amplitude,
            "amplitude_error": peak.amplitude_error,
            "area": peak.area,
            "area_error": peak.area_error,
            "chi_square": result.chi_square,
            "reduced_chi_square": result.reduced_chi_square,
            "degrees_of_freedom": result.degrees_of_freedom,
        }
        for i, peak in enumerate(result.peaks)
    ]
    return pd.DataFrame(rows)


def parameters_to_pandas(result: FitResult):
    """Return fitted optimizer parameters and their standard errors as rows."""
    import pandas as pd

    rows = [
        {
            "parameter": name,
            "value": value,
            "standard_error": result.parameter_errors.get(name),
        }
        for name, value in result.parameters.items()
    ]
    return pd.DataFrame(rows)