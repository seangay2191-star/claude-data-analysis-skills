# Claude data analysis skills

[![tests](https://github.com/seangay2191-star/claude-data-analysis-skills/actions/workflows/tests.yml/badge.svg)](https://github.com/seangay2191-star/claude-data-analysis-skills/actions/workflows/tests.yml)

Agent skills for protein engineering and biophysics data analysis, written and
used at the bench by a molecular neuroscientist. Each one takes a raw instrument
export or structure prediction output and returns a quantitative answer with the
diagnostics needed to decide whether to trust it.

A skill is a folder holding an instruction file and the scripts it calls. Claude
loads the instructions when the task matches and runs the scripts. The scripts
are ordinary Python and run standalone, with or without an agent.

The design goal throughout is not automation but **auditability**: every skill is
built around the specific ways its analysis goes wrong silently, and each returns
the evidence a reviewer would need to catch that.

---

## Skills

| Skill | Input | Output |
|---|---|---|
| [`af3-kinase-binding`](skills/af3-kinase-binding) | AlphaFold3 results folder | Interface confidence decomposed per chain pair, PAE maps, ATP-competition call |
| [`binder-complex-figures`](skills/binder-complex-figures) | AlphaFold or PDB files | Batch publication figures, target surface and binder cartoon, headless Mol* |
| [`mst-csv-to-excel`](skills/mst-csv-to-excel) | NanoTemper MST CSV export | Formatted workbook, replicates pivoted and averaged |
| [`mst-kd-plot`](skills/mst-kd-plot) | MST workbook | Kd from a 3-parameter sigmoidal fit, SVG and 300 dpi TIFF |
| [`protein-assay-quant`](skills/protein-assay-quant) | BCA/Bradford plate reader export | 4PL standard curve, interpolated concentrations, per-replicate CV |

---

## Worked examples

Everything below was produced by running the scripts in this repository on
synthetic data generated from a known ground truth, so the recovered values can
be checked against the parameters that produced them. Regenerate it all with:

```bash
cd examples
python make_synthetic_data.py
```

### Kd from MST

Simulated ladder, true Kd 180 nM, three replicates, Gaussian noise.
Recovered **180.9 ± 7.1 nM**, R² = 0.9991.

![MST binding curve](examples/output/mst_example_Kd_plot.png)

### Protein quantification from a BCA plate

Simulated 96-well plate, standards 0 to 2000 µg/mL in triplicate, two unknowns
at a true 310 and 870 µg/mL. The 4PL fit returned R² = 0.9999 and recovered
**306 to 324** and **863 to 886 µg/mL** across replicates.

![BCA standard curve](examples/output/standard_curve.png)

`af3-kinase-binding` and `binder-complex-figures` work
on structural inputs and are run against your own AlphaFold output or PDB files;
there is no synthetic example for them here, because a fabricated structure
would not demonstrate anything real.

---

## A bug these examples caught

Building the examples above against a known ground truth exposed a defect that
had survived ordinary use. It is fixed here, and it is the reason the examples
exist.

**A sigmoidal fit constrained by an arbitrary fence.** In the MST model `top` is
the plateau at low ligand and `bottom` the plateau at high ligand, but the
parameter bounds were centred the other way round, on the data's minimum and
maximum, with a hard-coded slack of 50 permille. That is only correct when Fnorm
*falls* with ligand. On a rising curve wider than the slack, the true `top` lies
outside its own lower bound, so the optimizer clamped it there, bent the midpoint
to compensate, and returned a converged-looking **528 nM for a true 180 nM** with
no warning.

Kd is the midpoint of a curve and has no dependence on the size of the Fnorm
signal, so a fit whose answer changes with the signal amplitude is reporting an
artefact of its own constraints. The bounds are gone. The initial guess is read
from the data instead, and fit quality is reported rather than enforced: the
script prints R² and warns when the midpoint falls outside the measured ladder.
Across both signal directions, nine spans from 10 to 300 permille and four
affinities from 20 nM to 5 µM, the fit now recovers the true Kd exactly on
noiseless data, and over 1200 noisy replicates its error is centred on zero and
independent of span and direction.

---

## Running the scripts directly

```bash
# BCA / Bradford plate
python skills/protein-assay-quant/scripts/analyze.py \
    --file plate.csv \
    --standards "A1:0,A2:0,A3:0,B1:125,B2:125,B3:125" \
    --unknowns "G7,G8,G9" \
    --output-dir ./output --units "ug/mL"

# MST: instrument export -> workbook -> Kd
python skills/mst-csv-to-excel/scripts/convert_mst_csv.py raw.csv binding.xlsx
python skills/mst-kd-plot/scripts/plot_mst_kd.py binding.xlsx

# AlphaFold3 kinase + binder
python skills/af3-kinase-binding/scripts/confidence.py <results_dir>
```

Requires Python 3.10+, `numpy`, `scipy`, `pandas`, `matplotlib`, `openpyxl`.

```bash
pip install numpy scipy pandas matplotlib openpyxl
```

---

## Tests

```bash
pip install pytest
pytest tests/
```

The suite builds data from parameters that are known exactly, runs the analysis
code on it, and asserts the recovered values match what went in. That is the
only kind of test that catches a fit which converges on the wrong answer, which
is what the defect above did.

The Kd tests assert the two things the physics requires and the old code
violated: the fitted Kd must not change with the amplitude of the Fnorm signal,
and must not change with its direction. They are checked across both directions,
nine spans from 10 to 300 permille and four affinities from 20 nM to 5 µM, plus
1200 noisy replicates asserting the error is centred on zero rather than merely
small. Run against the original bounded fit, 20 of those 72 parameter sets fail
and the span-independence check returns 1,000,000 nM against a true 180 nM.

---

## Using them as Claude skills

Copy any folder under `skills/` into your Claude skills directory, or upload it
in the Claude app. The `SKILL.md` frontmatter description is what decides when
the skill triggers.
