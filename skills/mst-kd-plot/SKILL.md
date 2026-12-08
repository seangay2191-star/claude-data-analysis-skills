---
name: mst-kd-plot
description: >
  Generate a Kd binding curve plot from MST (MicroScale Thermophoresis) averaged
  data. Use this skill whenever the user wants to plot MST binding data, fit a
  sigmoidal curve to Fnorm vs concentration data, visualize a Kd curve, or export
  MST figures as SVG or TIFF. Outputs both an SVG (vector, publication-ready) and
  a TIFF (300 dpi, for journals) from the Averaged Values sheet of an MST Excel
  workbook. Triggers on: "plot Kd", "graph binding curve", "MST figure", "Fnorm
  plot", "sigmoidal fit", "make SVG/TIFF from MST data".
---

# MST Kd Plot Generator

## What this skill does

Takes the **Averaged Values** sheet from an MST Excel workbook (produced by the
`mst-csv-to-excel` skill or equivalent) and generates a publication-quality
binding curve with:

- X-axis: -log10([Ligand]) in molar units
- Y-axis: Fnorm (per mille)
- Data points with standard deviation error bars
- 3-parameter sigmoidal fit (Bottom, Top, logKd; Hill slope fixed at 1)

Saves two output files alongside the input Excel file:
- `<basename>_Kd_plot.svg` -- vector format, infinitely scalable
- `<basename>_Kd_plot.tiff` -- 300 dpi raster, suitable for journal submission

## Fitting model

3-parameter logistic (3PL), Hill slope = 1:

```
Fnorm = Bottom + (Top - Bottom) / (1 + 10^(logKd - x))
```

where `x = -log10([L])` and `logKd = -log10(Kd)`.

The fit reports Kd in nM. Note: if the concentration range does not span both
plateaus, the uncertainty on Kd will be large -- flag this to the user.

## How to run

```bash
python scripts/plot_mst_kd.py <input.xlsx> [sheet_name]
```

- `input.xlsx`: path to the MST Excel workbook
- `sheet_name` (optional): defaults to `Averaged Values`

Outputs are saved to the same directory as the input file.

## Expected input columns

- `Ligand Concentration [M] (averaged)`
- `AveragedFnorm [per mille]`
- `Stdev`

## Plot style

- Data points: dark blue (#1F4E79) filled circles
- Error bars: medium blue (#5B9BD5), capped
- Fit curve: dark red (#C00000) solid line
- No legend, no pKd annotation
- Top and right spines removed
