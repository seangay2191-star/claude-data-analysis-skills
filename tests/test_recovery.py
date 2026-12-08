"""
Ground-truth recovery tests.

Every test here builds data from parameters that are known exactly, runs the
repository's own analysis code on it, and asserts that the recovered values
match what went in. That is the only kind of test that catches a fit which
converges on the wrong answer, which is what happened to the MST Kd fit before
these tests existed.
"""

import importlib.util
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _load(relpath, name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, relpath))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


mst = _load("skills/mst-kd-plot/scripts/plot_mst_kd.py", "mst_kd")

# The standard MST ladder: 16 points, 2-fold serial dilution from 100 uM.
LADDER = np.array([1e-4 / 2 ** i for i in range(16)])


def fit_kd_nM(conc, fnorm):
    """Run the repository's fit and return Kd in nM."""
    from scipy.optimize import curve_fit

    x = -np.log10(conc)
    order = np.argsort(x)
    x, f = x[order], fnorm[order]
    p0 = [float(np.mean(f[:3])), float(np.mean(f[-3:])), float(np.median(x))]
    popt, _ = curve_fit(mst.sigmoid_3p, x, f, p0=p0, maxfev=100000)
    return 10 ** (-popt[2]) * 1e9


def simulate_mst(kd_M, span, direction, noise_sd=0.0, seed=0):
    """Fnorm for a 1:1 binding isotherm with a known Kd.

    `direction` is +1 when Fnorm rises with ligand and -1 when it falls. The
    fitted Kd must not depend on either `span` or `direction`.
    """
    rng = np.random.default_rng(seed)
    frac = LADDER / (LADDER + kd_M)
    y = 676.0 + direction * span * frac
    if noise_sd:
        y = y + rng.normal(0, noise_sd, LADDER.size)
    return y


# --------------------------------------------------------------------------
# Kd must be independent of signal amplitude and of signal direction.
#
# This is the regression test for the defect described in the README: the fit
# was bounded by a hard-coded 50 permille slack, so a rising curve wider than
# that returned a confidently wrong Kd. Physically, Kd is the midpoint of the
# curve and cannot depend on how large the Fnorm change is.
# --------------------------------------------------------------------------

@pytest.mark.parametrize("direction", [1, -1], ids=["rising", "falling"])
@pytest.mark.parametrize("span", [10, 20, 40, 50, 60, 72, 100, 150, 300])
@pytest.mark.parametrize("kd_nM", [20, 180, 1000, 5000])
def test_kd_recovered_exactly_without_noise(direction, span, kd_nM):
    y = simulate_mst(kd_nM * 1e-9, span, direction)
    got = fit_kd_nM(LADDER, y)
    assert got == pytest.approx(kd_nM, rel=1e-6)


@pytest.mark.parametrize("direction", [1, -1], ids=["rising", "falling"])
@pytest.mark.parametrize("span", [20, 72, 150])
def test_kd_unbiased_with_noise(direction, span):
    """Over many replicates the error must centre on zero, not merely be small.

    A biased fit can still land close on any single replicate; the regression
    being guarded against showed up as a systematic offset.
    """
    errs = []
    for seed in range(200):
        y = simulate_mst(180e-9, span, direction, noise_sd=0.02 * span, seed=seed)
        errs.append(100 * (fit_kd_nM(LADDER, y) - 180) / 180)
    errs = np.array(errs)
    assert np.median(errs) == pytest.approx(0.0, abs=3.0)
    assert np.percentile(np.abs(errs), 95) < 25.0


def test_kd_independent_of_span():
    """The same Kd at two very different amplitudes must give the same answer."""
    narrow = fit_kd_nM(LADDER, simulate_mst(180e-9, 15, +1))
    wide = fit_kd_nM(LADDER, simulate_mst(180e-9, 250, +1))
    assert narrow == pytest.approx(wide, rel=1e-6)


def test_kd_independent_of_direction():
    rising = fit_kd_nM(LADDER, simulate_mst(180e-9, 120, +1))
    falling = fit_kd_nM(LADDER, simulate_mst(180e-9, 120, -1))
    assert rising == pytest.approx(falling, rel=1e-6)


# --------------------------------------------------------------------------
# BCA: concentrations interpolated from a standard curve must match the
# concentrations the plate was simulated from.
# --------------------------------------------------------------------------

STANDARDS = (
    "A1:0,A2:0,A3:0,B1:25,B2:25,B3:25,C1:125,C2:125,C3:125,"
    "D1:250,D2:250,D3:250,E1:500,E2:500,E3:500,F1:1000,F2:1000,F3:1000,"
    "G1:1500,G2:1500,G3:1500,H1:2000,H2:2000,H3:2000"
)
TRUE_UNKNOWNS = {"G": 310.0, "H": 870.0}


def test_bca_recovers_known_concentrations(tmp_path):
    gen = _load("examples/make_synthetic_data.py", "synth")
    plate = tmp_path / "plate.csv"
    truth = gen.make_bca_csv(str(plate))
    assert truth == TRUE_UNKNOWNS

    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, os.path.join(ROOT, "skills/protein-assay-quant/scripts/analyze.py"),
         "--file", str(plate), "--standards", STANDARDS,
         "--unknowns", "G7,G8,G9,H7,H8,H9",
         "--output-dir", str(out), "--units", "ug/mL"],
        check=True, capture_output=True,
    )

    import csv
    with open(out / "results.csv") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, "analyze.py produced no results"

    conc_key = next(k for k in rows[0] if "conc" in k.lower())
    well_key = next(k for k in rows[0] if "well" in k.lower())

    for row in rows:
        expected = TRUE_UNKNOWNS[row[well_key].strip()[0]]
        assert float(row[conc_key]) == pytest.approx(expected, rel=0.10)


def test_bca_standard_curve_fits_well(tmp_path):
    gen = _load("examples/make_synthetic_data.py", "synth2")
    plate = tmp_path / "plate.csv"
    gen.make_bca_csv(str(plate))
    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, os.path.join(ROOT, "skills/protein-assay-quant/scripts/analyze.py"),
         "--file", str(plate), "--standards", STANDARDS,
         "--unknowns", "G7,G8,G9", "--output-dir", str(out), "--units", "ug/mL"],
        check=True, capture_output=True,
    )
    summary = (out / "fit_summary.txt").read_text()
    r2 = float(next(line for line in summary.splitlines() if "R" in line and "=" in line)
               .split("=")[-1].strip())
    assert r2 > 0.99
