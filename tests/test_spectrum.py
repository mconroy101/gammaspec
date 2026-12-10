from pathlib import Path

import gammaspec as gs
import matplotlib.pyplot as plt

DATA_DIR = Path(__file__).parent / "data"


def test_load_spe_measurement():
    spe_file = DATA_DIR / "measurement.Spe"

    spectrum = gs.load_spe(spe_file)
    ax = gs.plot_spectrum(spectrum)
    plt.savefig(DATA_DIR/"test_plot.png", dpi=200)

    assert isinstance(spectrum, gs.Spectrum)
    assert spectrum.counts.ndim == 1
    assert spectrum.counts.size > 0
    assert spectrum.metadata["live_time"] <= spectrum.metadata["real_time"]
