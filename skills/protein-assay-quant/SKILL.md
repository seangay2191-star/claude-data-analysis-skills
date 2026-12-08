---
name: protein-assay-quant
description: >
  Use this skill whenever a user wants to analyze a BCA or Bradford protein assay from a raw
  plate reader or instrument export file. Triggers include: uploading a CSV/text file with
  absorbance readings, asking to "quantify protein concentration", "build a standard curve",
  "analyze my BCA data", "calculate protein from plate reader output", or any request
  involving normalization controls + unknown interpolation from a colorimetric protein assay.
  Always use this skill when the user has plate reader data and wants concentrations out — even
  if they don't say "skill" or "standard curve" explicitly.
---

# Protein Assay Quantification Skill

Analyzes raw plate reader exports from BCA or Bradford assays. Fits a 4-Parameter Logistic
(4PL) standard curve, interpolates unknown concentrations, generates a plot, and exports a
results table.

---

## Step 0 — Read the file

The user will upload a raw instrument export (CSV, TSV, or TXT). Use the file-reading skill
pattern: check `/mnt/user-data/uploads/` for the file, then read it with `bash_tool` or
`view`. Print the first ~20 rows so the user can confirm it parsed correctly.

Common plate reader formats:
- **BMG/CLARIOstar**: header metadata block, then a data table with well IDs and absorbance
- **Molecular Devices SpectraMax**: tab-delimited, well labels in column A
- **BioTek Epoch**: CSV with plate layout or column format
- **Generic**: two-column (well, absorbance) or single absorbance column in well order (A1→H12)

If the format is ambiguous, show the user the parsed table and ask them to confirm column
meanings before proceeding.

---

## Step 1 — Get well annotations from the user

After showing the parsed data, ask the user to specify:

1. **Standards**: which wells + their known concentrations (µg/mL or mg/mL — note the unit)
   - Example: "A1–A3 = 0, B1–B3 = 125, C1–C3 = 250, D1–D3 = 500, E1–E3 = 1000, F1–F3 = 2000"
   - Or: "STD wells are rows A–G, concentrations are 0, 62.5, 125, 250, 500, 1000, 2000"
2. **Unknowns**: which wells contain samples to quantify
   - Example: "H1–H12 are unknowns" or "columns 7–12, rows A–H"
3. **Replicates**: are standards/unknowns in duplicate or triplicate? (used for averaging + CV)
4. **Blank**: which well(s) are the blank (0 µg/mL standard or buffer-only)

You can accept natural language descriptions of well ranges — parse them into explicit well
lists. See `references/well-parsing.md` for well range parsing logic.

---

## Step 2 — Run the analysis script

Once you have the file path and well annotations, run the Python analysis script:

```bash
python /tmp/protein-assay-quant/scripts/analyze.py \
  --file <path_to_upload> \
  --standards "A1:0,A2:0,A3:0,B1:125,B2:125,..." \
  --unknowns "G1,G2,G3,H1,H2,H3" \
  --output-dir /tmp/protein-assay-quant/output \
  --units "ug/mL"
```

The script will:
1. Parse the raw file and extract absorbance by well
2. Average replicates and subtract blank
3. Fit a 4PL curve: `y = d + (a - d) / (1 + (x/c)^b)`
4. Report R² and curve parameters
5. Interpolate unknown concentrations from the fitted curve
6. Generate a PNG plot of the standard curve with unknowns overlaid
7. Export a CSV results table

If the script errors, diagnose using the file-reading skill and re-run with corrected parsing.

---

## Step 3 — Present results

After the script runs, show the user:

1. **Curve fit summary**: R², 4PL parameters (a, b, c, d), and a warning if R² < 0.99
2. **Standard curve plot**: inline via `present_files` (the PNG)
3. **Interpolated concentrations table** (inline, formatted):

| Sample | Well(s) | Mean Abs | CV% | Conc (µg/mL) |
|--------|---------|----------|-----|---------------|
| Unk-1  | G1–G3   | 0.842    | 1.3 | 387.2         |

4. **Exported CSV**: present via `present_files`

Flag any unknowns that fall **outside the standard curve range** (extrapolated values) — mark
them as `[EXTRAPOLATED]` and recommend dilution or rerun.

---

## Step 4 — Handle edge cases

| Situation | Action |
|-----------|--------|
| R² < 0.99 | Warn user, show residuals, suggest removing outlier standards |
| Unknown > max standard | Flag as extrapolated, recommend dilution |
| Unknown < min standard | Flag as below detection limit |
| High CV% (>10%) among replicates | Flag individual well as outlier |
| Blank absorbance unusually high | Warn about possible contamination |
| Only 2-point replicates | Note reduced statistical power |

---

## Notes on 4PL fitting

The 4PL model: `f(x) = d + (a - d) / (1 + (x/c)^b)`
- `a` = bottom asymptote (response at zero concentration)  
- `d` = top asymptote (response at infinite concentration)  
- `c` = EC50 (inflection point)  
- `b` = Hill slope

For BCA/Bradford, the curve is monotonically increasing. If the fit returns a negative Hill
slope or physically unreasonable parameters, fall back to a cubic spline and notify the user.

Inverse interpolation (concentration from absorbance) uses numerical root-finding on the
fitted 4PL. See the script for implementation details.

---

## Output files

All outputs go to `/tmp/protein-assay-quant/output/` and are copied to
`/mnt/user-data/outputs/` for download:

- `standard_curve.png` — plot with fitted curve, data points, unknowns
- `results.csv` — per-sample concentrations with CV%, flags
- `fit_summary.txt` — R², 4PL parameters, detection range

---

See `references/well-parsing.md` for well range → well list conversion logic.
See `scripts/analyze.py` for the full analysis implementation.
