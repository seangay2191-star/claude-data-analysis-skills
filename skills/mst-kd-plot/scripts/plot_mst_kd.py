"""
Generate SVG and TIFF Kd binding curve plots from MST averaged data.

Usage:
    python plot_mst_kd.py <input.xlsx> [sheet_name]

Outputs <basename>_Kd_plot.svg and <basename>_Kd_plot.tiff in the same
directory as the input file.
"""

import sys
import os
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings('ignore')


def sigmoid_3p(x, bottom, top, logKd):
    return bottom + (top - bottom) / (1 + 10 ** (logKd - x))


def plot_kd(xlsx_path, sheet_name='Averaged Values'):
    df = pd.read_excel(xlsx_path, sheet_name=sheet_name)

    conc_col = [c for c in df.columns if 'averaged' in c.lower() and 'concentration' in c.lower()][0]
    fnorm_col = [c for c in df.columns if 'averagedfnorm' in c.lower().replace(' ', '')][0]
    stdev_col = [c for c in df.columns if 'stdev' in c.lower()][0]

    df = df[[conc_col, fnorm_col, stdev_col]].dropna()
    conc = df[conc_col].values
    fnorm = df[fnorm_col].values
    stdev = df[stdev_col].values

    x = -np.log10(conc)
    order = np.argsort(x)
    x, fnorm, stdev = x[order], fnorm[order], stdev[order]

    # 3-parameter sigmoidal fit.
    #
    # In this parameterisation x = -log10[ligand], so `top` is the plateau at
    # LOW ligand and `bottom` the plateau at HIGH ligand. Fnorm may rise or
    # fall with ligand depending on the probe and the binding event, so
    # nothing here may assume an orientation.

    # Orient the initial guess from the data: compare the three highest-ligand
    # points (smallest x) with the three lowest-ligand points (largest x).
    high_lig = float(np.mean(fnorm[:3]))
    low_lig = float(np.mean(fnorm[-3:]))
    p0 = [high_lig, low_lig, float(np.median(x))]

    # No bounds. The plateaus and the midpoint are all determined by the data,
    # and any fence here is an arbitrary number with no physical meaning: Kd is
    # the midpoint of the curve and does not depend on the size of the Fnorm
    # signal. Bounding the plateaus is what let a wide, rising curve return a
    # confidently wrong Kd. The diagnostics below replace them.
    try:
        popt, pcov = curve_fit(sigmoid_3p, x, fnorm, p0=p0, maxfev=100000)
    except RuntimeError:
        popt = p0
        pcov = np.zeros((3, 3))
        print("Warning: fit did not converge; showing initial estimate.")

    bottom, top, logKd = popt
    perr = np.sqrt(np.diag(pcov))
    Kd_nM = 10 ** (-logKd) * 1e9
    Kd_nM_err = Kd_nM * np.log(10) * perr[2]

    # Fit diagnostics, in place of bounds: a Kd outside the measured ladder or
    # a poor R-squared mean the reported Kd is not trustworthy.
    resid = fnorm - sigmoid_3p(x, *popt)
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((fnorm - fnorm.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float('nan')

    if not (x.min() <= logKd <= x.max()):
        print("Warning: the fitted midpoint lies outside the measured concentration "
              "range; the Kd is an extrapolation.")
    if r2 < 0.95:
        print(f"Warning: poor fit (R^2 = {r2:.3f}).")

    x_fit = np.linspace(x.min() - 0.3, x.max() + 0.3, 500)
    y_fit = sigmoid_3p(x_fit, *popt)

    basename = os.path.splitext(xlsx_path)[0]
    title = os.path.splitext(os.path.basename(xlsx_path))[0].upper()

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.errorbar(x, fnorm, yerr=stdev, fmt='o', color='#1F4E79',
                ecolor='#5B9BD5', elinewidth=1.5, capsize=4,
                markersize=6, zorder=3)
    ax.plot(x_fit, y_fit, '-', color='#C00000', linewidth=2, zorder=2)
    ax.set_xlabel('−log₁₀ [Ligand] (M)', fontsize=12)
    ax.set_ylabel('Fnorm (‰)', fontsize=12)
    ax.set_title(f'{title} MST Binding Curve', fontsize=13, fontweight='bold')
    ax.tick_params(labelsize=10)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()

    svg_path = basename + '_Kd_plot.svg'
    tiff_path = basename + '_Kd_plot.tiff'
    fig.savefig(svg_path, format='svg', bbox_inches='tight')
    fig.savefig(tiff_path, format='tiff', dpi=300, bbox_inches='tight')
    plt.close(fig)

    print(f"Kd = {Kd_nM:.1f} +/- {Kd_nM_err:.1f} nM  (pKd = {logKd:.2f}, R^2 = {r2:.4f})")
    print(f"Saved: {svg_path}")
    print(f"Saved: {tiff_path}")


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python plot_mst_kd.py <input.xlsx> [sheet_name]")
        sys.exit(1)
    sheet = sys.argv[2] if len(sys.argv) > 2 else 'Averaged Values'
    plot_kd(sys.argv[1], sheet)
