# DOSY Lab 2.1.5 release notes

## Exported spectrum figures

- X and Y axis labels use twice their original font size. Axis tick values use 1.5 times their original font size.
- Exported 1D spectra preserve the colors of the integration regions and their signal IDs. IDs such as S1 and S2 use 1.5 times their original font size and are rotated 90 degrees counterclockwise. Integral values are omitted from the figure.
- Exported 2D maps omit the title. The intensity axes of the proton and diffusion projections have no labels, ticks or numbers. The main chemical-shift and diffusion axes retain their labels and tick values.

## Phase correction preview

Both phase previews use the current apodization, zero filling, reference and filter settings before baseline subtraction. This also applies when presaturation tail correction is selected. Applying the shared phase recalculates the main spectrum with the baseline settings from **Processing**. Cancel keeps the current main spectrum and its processing settings.

## Running this version

Download the source archive for `v2.1.5`, extract it and start **DOSY Lab.cmd**. For an existing Git checkout, update `main` or check out the `v2.1.5` tag.

[User guide](INSTRUKCJA.md) · [Scientific methods](SCIENTIFIC-METHODS.md) · [Changelog](../CHANGELOG.md)
