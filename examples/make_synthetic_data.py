#!/usr/bin/env python3
"""
Generate the synthetic example inputs used in this repository's examples.

Nothing here is real experimental data. Every value is simulated from a
known ground truth plus noise, so the example outputs can be checked
against the parameters that generated them.

Usage:
    python make_synthetic_data.py
"""

import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ─── 1. BCA plate reader export (protein-assay-quant) ────────────────────────
# Ground truth: 4PL-ish BCA response, standards in triplicate down column 1-3,
# three unknown samples in G/H.

def make_bca_csv(path, seed=0):
    rng = np.random.default_rng(seed)
    standards = [0, 25, 125, 250, 500, 1000, 1500, 2000]  # ug/mL
    rows = "ABCDEFGH"

    def absorbance(conc):
        # saturating BCA response, A562
        return 0.045 + 1.42 * (conc / (conc + 1250.0)) ** 0.95

    plate = {}
    for r, conc in zip(rows, standards):
        for c in (1, 2, 3):
            plate[f"{r}{c}"] = absorbance(conc) + rng.normal(0, 0.006)

    # three unknowns, triplicate, true concentrations below
    truth = {"G": 310.0, "H": 870.0}
    for r, conc in truth.items():
        for c in (7, 8, 9):
            plate[f"{r}{c}"] = absorbance(conc) + rng.normal(0, 0.008)

    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Well", "A562"])
        for r in rows:
            for c in range(1, 13):
                well = f"{r}{c}"
                if well in plate:
                    w.writerow([well, f"{plate[well]:.4f}"])
    return truth


# ─── 2. MST instrument CSV export (mst-csv-to-excel, mst-kd-plot) ────────────
# Ground truth: Kd = 180 nM, Fnorm spans 640 -> 712 permille, 3 replicates.

CONC_ORDER = [
    1e-4, 5e-5, 2.5e-5, 1.25e-5, 6.25e-6, 3.125e-6,
    1.5625e-6, 7.8125e-7, 3.90625e-7, 1.953125e-7,
    9.765625e-8, 4.8828125e-8, 2.44140625e-8,
    1.220703125e-8, 6.103515625e-9, 3.0517578125e-9,
]

TRUE_KD_M = 180e-9
FNORM_BOTTOM = 640.0
FNORM_TOP = 712.0


def make_mst_csv(path, seed=1, n_rep=3):
    """Mimic a NanoTemper MST export: semicolon-delimited, one row per
    replicate measurement, with the averaged columns carried alongside."""
    rng = np.random.default_rng(seed)

    def fnorm(conc):
        frac = conc / (conc + TRUE_KD_M)
        return FNORM_BOTTOM + (FNORM_TOP - FNORM_BOTTOM) * frac

    reps = {
        conc: [fnorm(conc) + rng.normal(0, 1.4) for _ in range(n_rep)]
        for conc in CONC_ORDER
    }

    header = [
        "Ligand Concentration [M]",
        "Fnorm [‰]",
        "Replicate Index",
        "Is Outlier",
        "Ligand Concentration [M] (averaged)",
        "AveragedFnorm [‰]",
        "Stdev",
    ]

    rows = []
    for rep in range(1, n_rep + 1):
        for conc in CONC_ORDER:
            rows.append([f"{conc:.10g}", f"{reps[conc][rep - 1]:.2f}", rep, "FALSE", "", "", ""])

    # the averaged block occupies the first len(CONC_ORDER) rows of its columns
    for i, conc in enumerate(CONC_ORDER):
        vals = np.array(reps[conc])
        rows[i][4] = f"{conc:.10g}"
        rows[i][5] = f"{vals.mean():.2f}"
        rows[i][6] = f"{vals.std(ddof=1):.2f}"

    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";")
        w.writerow(header)
        w.writerows(rows)
    return TRUE_KD_M


if __name__ == "__main__":
    data_dir = os.path.join(HERE, "data")
    os.makedirs(data_dir, exist_ok=True)

    truth = make_bca_csv(os.path.join(data_dir, "bca_plate.csv"))
    print("wrote data/bca_plate.csv")
    print(f"  true unknown concentrations: {truth} ug/mL")

    kd = make_mst_csv(os.path.join(data_dir, "mst_example.csv"))
    print("wrote data/mst_example.csv")
    print(f"  true Kd: {kd * 1e9:.0f} nM")
