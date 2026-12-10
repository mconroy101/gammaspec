"""Basic tests for peak fitting and fit-result plotting."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest
from pathlib import Path
import gammaspec as gs

DATA_DIR = Path(__file__).parent / "data"


def test_load_peak_fit():
    spe_file = DATA_DIR / "measurement.Spe"

    spectrum = gs.load_spe(spe_file)
    # ax = gs.plot_spectrum(spectrum)
    # plt.savefig(DATA_DIR/"test_plot.png", dpi=200)

    assert isinstance(spectrum, gs.Spectrum)
    # assert spectrum.counts.ndim == 1
    # assert spectrum.counts.size > 0
    # assert spectrum.metadata["live_time"] <= spectrum.metadata["real_time"]

    # fit = gs.PeakFitter().fit(spectrum, [1624], bounds= [1610, 1640], model="all")
    fit = gs.PeakFitter().fit_all(spectrum, [1624], bounds= [1610, 1640])
    gs.plot_fit(fit[0], mode="components")
    plt.savefig(DATA_DIR / "peak_fit.png", dpi=200)
    
# @pytest.fixture
# def synthetic_spectrum():
#     """Make a reproducible spectrum containing one Gaussian peak."""
#     rng = np.random.default_rng(2026)
#     channels = np.arange(201, dtype=float)
#     expected_counts = 20.0 + 500.0 * np.exp(
#         -0.5 * ((channels - 100.4) / 2.5) ** 2
#     )
#     counts = rng.poisson(expected_counts)
#     return Spectrum(counts=counts)


# @pytest.fixture
# def fit_result(synthetic_spectrum):
#     return PeakFitter().fit(
#         synthetic_spectrum,
#         peak_guesses=[100.0],
#         bounds=(85.0, 115.0),
#         model="gaussian_poly",
#         fwhm=6.0,
#     )


# def test_fit_recovers_peak_and_returns_uncertainties(fit_result):
#     assert fit_result.model == "gaussian_poly"
#     assert len(fit_result.peaks) == 1
#     assert fit_result.peaks[0].centroid == pytest.approx(100.4, abs=0.5)
#     assert fit_result.peaks[0].fwhm == pytest.approx(2.35482 * 2.5, abs=1.0)
#     assert fit_result.peaks[0].centroid_error > 0
#     assert fit_result.peaks[0].fwhm_error > 0
#     assert np.isfinite(fit_result.reduced_chi_square)
#     assert fit_result.fitted_y.shape == fit_result.y.shape


# def test_plot_fit_creates_axes_for_total_fit(fit_result):
#     ax = plot_fit(fit_result, mode="total")

#     assert ax.get_xlabel() == "Channel"
#     assert ax.get_ylabel() == "Counts / bin"
#     assert any(line.get_label().startswith("Total fit") for line in ax.lines)
#     plt.close(ax.figure)


# def test_plot_fit_adds_components_to_supplied_axes(fit_result):
#     _, supplied_ax = plt.subplots()

#     returned_ax = plot_fit(fit_result, ax=supplied_ax, mode="components")

#     assert returned_ax is supplied_ax
#     labels = [line.get_label() for line in supplied_ax.lines]
#     assert any(label.startswith("Total fit") for label in labels)
#     assert any("Polynomial" in label for label in labels)
#     assert any("Gaussian" in label for label in labels)
#     plt.close(supplied_ax.figure)


# def test_fixed_width_mode_is_not_supported(synthetic_spectrum):
#     with pytest.raises(ValueError, match="width_mode"):
#         PeakFitter().fit(
#             synthetic_spectrum,
#             peak_guesses=[100.0],
#             bounds=(85.0, 115.0),
#             model="gaussian_poly",
#             width_mode="fixed",
#         )
