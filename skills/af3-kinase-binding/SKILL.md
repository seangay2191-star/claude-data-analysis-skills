---
name: af3-kinase-binding
description: >
  Interpret AlphaFold3 / AlphaFold Server results for a KINASE plus a candidate
  binder (and optionally ATP or another ligand), to judge whether the binder is
  predicted to bind and how it relates to the active site. Use whenever the user
  has AlphaFold output (a results folder, an AlphaFold Server .zip, or files like
  *_model_0.cif, *_summary_confidences_*.json, *_full_data_*.json) and asks
  things like "does this binder bind", "interpret my AlphaFold result", "is this
  ATP-competitive", "does it compete with the substrate", "how confident is the
  interface", "make a PAE plot", or "where does the binder dock on my kinase".
  Trigger even if they only paste a ribbon image but mention it is an AlphaFold
  kinase + binder + ATP run, since the real answer needs the confidence files,
  not the picture. Do NOT use for fitting biophysical binding curves
  (MST/ITC/SPR Kd); for non-kinase complexes the confidence and interface steps
  still apply but skip the kinase competition step.
---

# Interpreting AlphaFold3 kinase + binder results

## What this skill is for

AlphaFold3 will place a binder and a ligand somewhere on almost any target, even
when there is no real interaction. A static cartoon (the kind the AlphaFold
Server shows) is a single pose, not evidence of binding. The job of this skill
is to move past the picture and read the quantitative confidence output, the
3D interface geometry, and — for kinases — the binder's position relative to
the catalytic machinery, then deliver an honest, well-caveated binding verdict.

Frame the answer around three distinct questions, because they have different
answers and users often conflate them:

1. Does AlphaFold place the binder confidently? (interface ipTM, PAE, pLDDT,
   reproducibility across the 5 models)
2. Where does it dock, and does it overlap the ATP site or the
   phosphoacceptor-substrate groove? (distance-based geometry)
3. Does it actually bind / compete in reality? (AF3 cannot answer this — it has
   no concept of affinity; this needs an experiment)

Always keep these separate in the write-up.

## Inputs

An AlphaFold3 / AlphaFold Server job, supplied as either:
- a folder containing `*_model_*.cif`, `*_summary_confidences_*.json`,
  `*_full_data_*.json`, and usually `*_job_request.json`, or
- the AlphaFold Server `.zip` (the scripts unzip it automatically).

If the user only has a screenshot, explain that the picture cannot answer the
binding question and ask them for the downloaded results folder or .zip.

## Workflow

Work in order. The three scripts share `scripts/af3common.py` (a dependency-free
mmCIF parser plus job-location helpers). They need `numpy` and `matplotlib`
(`pip install numpy matplotlib --break-system-packages`). All scripts take the
results directory as the first argument and auto-detect chains: longest protein
chain = target/kinase, next protein chain = binder, any ligand chain = ATP.

### Step 1 — Confidence metrics and binding readout

```
python scripts/confidence.py <results_dir>
```

Prints, per model and ranked by AF3 `ranking_score`: overall ipTM/pTM, clash
flag, the full `chain_pair_iptm` matrix, per-chain mean pLDDT, and the minimum
inter-chain PAE. The single most useful numbers are the interface ipTM for the
kinase–binder pair and its consistency across all 5 models.

Reading guide: interface ipTM above ~0.6 is suggestive of a real interface,
0.4–0.6 is ambiguous, below ~0.4 is weak. Reproducibility matters as much as the
best single value — a genuine interface gives similar ipTM and a similar pose in
all 5 models; a spurious one scatters. A confidently placed ATP in the canonical
pocket (kinase–ATP ipTM typically high) is a good sanity check that the fold and
run are trustworthy.

### Step 2 — Interface geometry and figures

```
python scripts/interface.py <results_dir> [--cutoff 5.0]
```

Computes distance-based contacts (heavy-atom ≤ cutoff) from the real
coordinates, independent of AF3's `contact_probs`, so it cross-checks Step 1.
Writes `PAE_top_model.png`, `PAE_all_models.png`, `contact_map.png`,
`interface_3D.png`, and `interface_contacts.csv`, and prints the target
interface residues, the closest per-residue contacts, and the binder–ligand
minimum distance (tells you whether the binder touches ATP).

### Step 3 — Kinase substrate-competition analysis

```
python scripts/kinase_competition.py <results_dir>
```

Locates the catalytic motifs by sequence (Gly-rich P-loop, VAIK catalytic Lys,
HRD catalytic Asp, DFG Asp) and measures the binder's distance to the ATP
gamma-phosphate and the catalytic residues, then classifies the binder as
ATP-competitive, substrate(phosphoacceptor)-competitive, or non-orthosteric /
possibly allosteric. Skip this step for non-kinase targets.

Two senses of "substrate" must be distinguished in the answer: the nucleotide
(ATP) and the protein/peptide phosphoacceptor. The phosphoacceptor binds in the
cleft with its target residue next to the HRD Asp and the gamma-phosphate, so a
binder that is far (>~10 Å) from both of those is not positioned to block it.

### Step 4 — Verify (do not skip)

This is a quantitative analysis, so check it. Re-derive at least one key result
by an independent route — e.g. recompute interface contacts directly from the
.cif with a fresh parser, or confirm the catalytic-motif residue numbers and the
binder–catalytic-center distances independently. If a verification subagent is
available, spawn one and give it the raw file paths and the specific numeric
claims to reproduce. Report CONFIRMED / DISCREPANCY with the actual numbers.

## Output: the write-up

Lead with the three-way framing above. State the binding verdict in plain terms
(e.g. "moderate-confidence, reproducible prediction of a hinge-adjacent
interface"), back it with the specific numbers (interface ipTM range across
models, binder pLDDT, min interface PAE, key contacts, distances to ATP and the
catalytic center), and be explicit about what the prediction does and does not
establish.

Always include the honest caveats:
- AF3 predicts geometry, not affinity; a confident pose is not a Kd or a binding
  assay.
- AF3 ligand/complex predictions can produce plausible-looking but unreliable
  poses, so meaningful results warrant orthogonal validation (PAE inspection,
  MD stability, and ultimately an experiment).
- If the protein substrate was not in the job, substrate competition is inferred
  from geometry, not directly modeled.
- The decisive experiment for competition is a kinase activity assay ± binder: a
  competitive binder shifts Km, an allosteric one changes kcat/Vmax.

Present the generated figures to the user. Offer concrete next steps (PAE
inspection, helical-wheel of the binder if it looks amphipathic, MD, or the
activity assay) rather than overstating the prediction.

## Reference values (rules of thumb)

- ipTM: >0.8 high, 0.6–0.8 good, 0.4–0.6 ambiguous, <0.4 low (interface-level).
- pLDDT: >90 very high, 70–90 confident, 50–70 low, <50 disordered.
- PAE: low inter-chain PAE (dark off-diagonal block) = confident relative
  placement; this is the closest thing AF3 offers to a binding signal.
- Heavy-atom contact ≤4–5 Å = direct contact; >~10 Å from a site = not occluding
  it.
