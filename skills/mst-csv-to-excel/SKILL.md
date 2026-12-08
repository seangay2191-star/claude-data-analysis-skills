---
name: mst-csv-to-excel
description: >
  Convert MST (MicroScale Thermophoresis) instrument CSV exports to clean,
  formatted Excel workbooks. Use this skill whenever the user has a .csv file
  from an MST instrument (Monolith, NanoTemper) and wants it in Excel format,
  asks to "clean up" or "reformat" MST data, or mentions Fnorm, binding data,
  or thermophoresis CSV files. The output is a two-sheet .xlsx: one sheet with
  raw replicate values pivoted by the standard concentration ladder, and one
  with the averaged values and standard deviations.
---

# MST CSV to Excel Converter

## What this skill does

NanoTemper Monolith software exports MST binding data as semicolon-delimited
CSV files. These are hard to read because:
- Columns for raw data, averaged data, and fitted curve data are all mixed
  together in one wide table
- Scientific notation concentrations are not sorted intuitively
- There is no formatting

This skill converts those files into a clean two-sheet Excel workbook.

## Standard concentration ladder

MST experiments use a serial dilution across these 16 concentrations (M),
from highest to lowest. Individual datasets may be missing some values:

```
1e-4, 5e-5, 2.5e-5, 1.25e-5, 6.25e-6, 3.125e-6,
1.5625e-6, 7.8125e-7, 3.90625e-7, 1.953125e-7,
9.765625e-8, 4.8828125e-8, 2.44140625e-8,
1.220703125e-8, 6.103515625e-9, 3.0517578125e-9
```

## Output format

**Sheet 1 — Raw Values** (dark blue header):
- Rows = concentration values (high to low, aligned to the standard ladder)
- Columns = `Ligand Concentration [M]`, then one `Fnorm Replicate N [‰]` column per replicate
- Missing concentrations for a given replicate appear as blank cells

**Sheet 2 — Averaged Values** (dark green header):
- Columns: `Ligand Concentration [M] (averaged)`, `AveragedFnorm [‰]`, `Stdev`
- One row per concentration that has averaged data

Both sheets are formatted as Excel Tables (sortable/filterable), use Arial 10pt,
have frozen header rows, and use alternating row shading.

## How to run the conversion

Use the bundled script `scripts/convert_mst_csv.py`. It takes an input CSV path
and an output .xlsx path:

```bash
python scripts/convert_mst_csv.py <input.csv> <output.xlsx>
```

Save the output .xlsx to the same folder as the input CSV unless the user
specifies otherwise. Name it the same as the CSV (e.g. `ck5.csv` → `ck5.xlsx`).

## Handling multiple files

If the user provides multiple CSV files, convert them all using the same script
in a loop. Each gets its own .xlsx with the same base name.

## Input CSV format

The script expects semicolon-delimited CSVs with these columns (in any order):
- `Ligand Concentration [M]`
- `Fnorm [‰]`
- `Replicate Index`
- `Is Outlier`
- `Ligand Concentration [M] (averaged)`
- `AveragedFnorm [‰]`
- `Stdev`

Files exported from NanoTemper MO.Control or MO.Affinity Analysis software
match this format automatically.
