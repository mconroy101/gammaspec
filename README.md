# gammaspec

**Author:** Max Conroy

## Overview

`gammaspec` is a Python package for loading gamma-ray spectra, fitting photopeaks, inspecting fit parameters and uncertainties, and plotting fit results.

It currently includes the following features:

- Represent spectrum counts, channel coordinates, calibration, and measurement metadata with a `Spectrum` object.
- Load MAESTRO `.Spe` files with `load_spe` and text spectra with the corresponding loader, if included in the installed version.
- Fit one or more peaks using four peak/background model families.
- Choose either energy-scaled shared widths (`width_mode="scaled"`, the default) or independent widths (`width_mode="independent"`).
- Receive structured fit and per-peak result objects with uncertainties and fit diagnostics.
- Plot the complete fit or individual model components, using a new or supplied Matplotlib axes.
- Optionally convert fit results to Polars DataFrames.

## Installation

Clone the repository and change into its root directory. Create and activate a virtual environment:

```bash
python -m venv .venv
```

Activate it with the command for your platform:

```bash
# macOS / Linux
source .venv/bin/activate

# Windows PowerShell
.venv\Scripts\Activate.ps1
```

It is recommended to install the package in editable mode:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

The fitter requires NumPy, SciPy, and `uncertainties`. Plotting requires Matplotlib. If the project defines development extras, install them with `python -m pip install -e ".[dev]"`.

The package can then be imported into any Python script:

```python
import gammaspec as gs
```

## Load and inspect a spectrum

Load a MAESTRO `.Spe` file using the package's public loader:

```python
from pathlib import Path
import gammaspec as gs

spectrum = gs.load_spe(Path("data/measurement.Spe"))
print(spectrum.counts)
print(spectrum.metadata)
```

You can also load a `.txt` file using `gs.load_txt()`, or construct a spectrum from an array of bin counts:

```python
import numpy as np
import gammaspec as gs

counts = np.array([3, 8, 19, 42, 17, 6])
spectrum = gs.Spectrum(counts=counts)
```
The exact metadata fields available depend on the input format. For `.Spe` data, measurement metadata includes live and real times, and may also include an energy calibration. If no energy calibration is included, it can be defined manually:

```python
spectrum = gs.Spectrum(
    counts=counts,
    calibration=(0.0, 0.5),  # energy = 0.0 + 0.5 * channel
)
```

A spectrum can be viewed before fitting:

```python
import matplotlib.pyplot as plt

ax = gs.plot_spectrum(spectrum)
ax.set_xlabel("Channel")
ax.set_ylabel("Counts per channel")
plt.show()
```

Plotting functions return an axes and do not display a figure automatically. This lets you add titles, labels, or other curves before calling `plt.show()` or saving the figure.


## Peak fitting

To fit one or multiple peaks, approximate peak positions and a fit interval that includes the peak and enough surrounding continuum to constrain the background. The guesses and bounds must use the same coordinate system. By default, the fitter uses channels:

```python
fitter = gs.PeakFitter()

result = fitter.fit(
    spectrum,
    peak_guesses=[1624],
    bounds=(1610, 1640),
    model="gaussian_step_poly",
)
```

The fit interval is specified by coordinate values and includes both endpoints. If you provide several peak guesses, the model fits them together with one local background over the selected interval. Joint fitting is useful when peaks overlap or share a continuum.

If the spectrum has a valid energy calibration, you can fit using energy coordinates instead:

```python
result = fitter.fit(
    spectrum,
    peak_guesses=[477.6, 511],
    bounds=(460.0, 525.0),
    model="gaussian_step_poly",
    x_axis="energy",
)
```


### Available peak models

A photopeak is commonly approximated by a Gaussian detector-response function. The fitter combines one or more peak shapes with a local background model. The available `model` choices are:

| Model | Terms included |
| --- | --- |
| `"gaussian_poly"` | Gaussian peak(s) plus a quadratic polynomial continuum |
| `"gaussian_step_poly"` | Gaussian peak(s), a smoothed step associated with the peak response, and a quadratic polynomial continuum |
| `"tailed_gaussian_poly"` | Gaussian peak(s), a low-energy tail, and a quadratic polynomial continuum |
| `"tailed_gaussian_step_poly"` | Gaussian peak(s), low-energy tail(s), smoothed step(s), and a quadratic polynomial continuum |

The quadratic polynomial describes the local baseline/continuum across the fit interval; it is not intended to model the entire spectrum. The step is an empirical, smoothed edge-like contribution under a peak. The low-energy tail adds an asymmetric response component. Such a tail can represent incomplete charge collection or other detector-response effects, but a fitted tail by itself does not establish its physical cause.

To assist with choosing the best fit model, the (reduced) chi-square values for each fit are returned. The addition of a tail/step can improve the fit quality, but it is important to ensure they are physically motivated additions.

It is also possible to fit with all of the above models via the function `fitter.fit_all()`:

```python
candidates = fitter.fit_all(
    spectrum,
    peak_guesses=[477.5, 510.5],
    bounds=(460.0, 525.0),
    width_mode="scaled",
    x_axis="energy",
)

best_result = candidates[0]
```

This returns a tuple of fit results, sorted by chi-square.

Alternatively, `fit(..., model="all")` returns the fit with the lowest reduced chi-square value. `fit_all` may omit models that fail; it raises an error if all attempted models fail. 

### Width modes and initial guesses

Widths are fitted parameters and not fixed, however they can be constrained via the expected detector resolution. There are two width strategies:

- `width_mode="scaled"` (default): fit a reference width and scale other peak widths as $$\sigma_i = \sigma_1 \sqrt{x_i / x_1}$$.
- `width_mode="independent"`: fit an independent sigma for each peak.

For example:

```python
# Scaled widths (default); one shared FWHM starting guess
result = fitter.fit(
    spectrum,
    peak_guesses=[477.5, 510.5],
    bounds=(460.0, 525.0),
    model="gaussian_step_poly",
    width_mode="scaled",
    fwhm=3.5,
    x_axis="energy",
)

# Independent widths; one starting FWHM per peak
result = fitter.fit(
    spectrum,
    peak_guesses=[477.5, 510.5],
    bounds=(460.0, 525.0),
    model="gaussian_step_poly",
    width_mode="independent",
    fwhm=[3.2, 3.8],
    x_axis="energy",
)
```

Intial guesses for `fwhm` and `heights` can be provided as either positive scalars or one positive starting value per peak. In scaled-width mode, only one shared FWHM guess is accepted. If omitted, the fitter uses its built-in starting estimates.


## Read the fit results

The returned `FitResult` contains fit-level diagnostics and a collection of `PeakResult` objects. For example:

The returned `FitResult` contains the selected model, named fitted parameters and parameter errors, covariance matrix, raw and reduced chi-square, degrees of freedom, fitted peaks, fit-range `x` and `y` arrays, model predictions in `fitted_y`, and the coordinate label in `x_axis`.

Typically, the values that will be required are the `PeakResult` objects, which contains:
- `centroid`, `centroid_error`
- `sigma`, `sigma_error`
- `fwhm`, `fwhm_error`
- `amplitude`, `amplitude_error`
- `area`, `area_error`

These can be accessed via:

```python
peak = result.peaks[0]

print(f"Centroid: {peak.centroid:.3f} ± {peak.centroid_error:.3f}")
print(f"FWHM: {peak.fwhm:.3f} ± {peak.fwhm_error:.3f}")
print(f"Peak amplitude: {peak.amplitude:.1f} ± {peak.amplitude_error:.1f}")
print(f"Peak area: {peak.area:.1f} ± {peak.area_error:.1f}")

print(f"Reduced chi-square: {result.reduced_chi_square:.3f}")
```

Uncertainties on derived quantities are propagated from the fitted parameter covariance, including parameter correlations, using the `uncertainties` package. They describe local statistical uncertainty under the chosen model and fitting assumptions. They do not include background-model uncertainty, detector systematics, or other systematic effects.


## Plotting fits

`plot_fit` draws the total fit by default. Pass `mode="components"` to include the polynomial background and individual peak components. If `ax` is omitted, a new figure and axes are created; if an axes is supplied, the plot is added there. The function returns the axes and does not call `show()`.

```python
import matplotlib.pyplot as plt

ax = gs.plot_fit(result, mode="total")
ax.set_title("Peak fit")
plt.show()
```

Add a component plot to an existing axes:

```python
fig, ax = plt.subplots()
gs.plot_fit(result, ax=ax, mode="components")
ax.set_title("Fit components")
plt.show()
```


## Export results to Polars (or Pandas if you like slow things)

The fit results can then be exported to a dataframe. This can either be Polars or Pandas:

```python
peaks_df = gs.peaks_to_polars(result)
parameters_df = gs.parameters_to_polars(result)

print(peaks_df)
print(parameters_df)
```

Replace `to_polars` with `to_pandas` to change the dataframe package of choice.

`peaks_to_polars` returns one row per fitted peak and includes information about each peak fit. `parameters_to_polars` returns one row per parameter, with its fitted value and standard error.

The peaks dataframe can be combined with other fit results very easily to collate all of the peak-fit information. Export is then easy as well, for example by writing to clipboard:

```python
df_1 = gs.peaks_to_polars(result_1)
df_2 = gs.peaks_to_polars(result_2)

df = pl.concat([df_1, df_2])

df.write_clipboard()
```



## Minimal end-to-end example

```python
from pathlib import Path
import matplotlib.pyplot as plt
import gammaspec as gs

spectrum = gs.load_spe(Path("data/measurement.Spe"))
fitter = gs.PeakFitter()

result = fitter.fit(
    spectrum,
    peak_guesses=[1624],
    bounds=(1610, 1640),
    model="gaussian_step_poly",
    width_mode="scaled",
)

peak = result.peaks[0]
print(f"Centroid: {peak.centroid:.2f} ± {peak.centroid_error:.2f}")
print(f"FWHM: {peak.fwhm:.2f} ± {peak.fwhm_error:.2f}")
print(f"Area: {peak.area:.1f} ± {peak.area_error:.1f}")
print(f"Reduced chi-square: {result.reduced_chi_square:.2f}")

gs.plot_fit(result, mode="components")
plt.show()
```