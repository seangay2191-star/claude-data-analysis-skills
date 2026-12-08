#!/usr/bin/env python3
"""
protein-assay-quant: analyze.py
Fits a 4PL standard curve from BCA/Bradford plate reader data and
interpolates unknown sample concentrations.

Usage:
    python analyze.py \
        --file path/to/data.csv \
        --standards "A1:0,A2:0,A3:0,B1:125,B2:125,B3:125" \
        --unknowns "G1,G2,G3,H1,H2,H3" \
        --output-dir ./output \
        --units "ug/mL"
"""

import argparse
import csv
import json
import math
import os
import re
import sys
from collections import defaultdict

# ── optional dependencies (install if missing) ──────────────────────────────
try:
    import numpy as np
    from scipy.optimize import curve_fit, brentq
    from scipy.interpolate import CubicSpline
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
except ImportError:
    print("Installing required packages...")
    os.system("pip install numpy scipy matplotlib --break-system-packages -q")
    import numpy as np
    from scipy.optimize import curve_fit, brentq
    from scipy.interpolate import CubicSpline
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker

# ── 4PL model ────────────────────────────────────────────────────────────────

def four_pl(x, a, b, c, d):
    """4-Parameter Logistic: f(x) = d + (a-d) / (1 + (x/c)^b)"""
    return d + (a - d) / (1.0 + (x / c) ** b)

def fit_4pl(concentrations, absorbances):
    """Fit 4PL curve. Returns (params, r2, success, fallback_spline)."""
    x = np.array(concentrations, dtype=float)
    y = np.array(absorbances, dtype=float)

    # Initial guesses
    a0 = y.min()
    d0 = y.max()
    c0 = np.median(x[x > 0]) if np.any(x > 0) else 1.0
    b0 = 1.0

    try:
        params, _ = curve_fit(
            four_pl, x, y,
            p0=[a0, b0, c0, d0],
            bounds=([0, 0.1, 1e-6, 0], [np.inf, 10, np.inf, np.inf]),
            maxfev=10000
        )
        y_pred = four_pl(x, *params)
        ss_res = np.sum((y - y_pred) ** 2)
        ss_tot = np.sum((y - np.mean(y)) ** 2)
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0

        # Sanity check on Hill slope and monotonicity
        if params[1] < 0:
            raise ValueError("Negative Hill slope — non-monotonic fit")

        return params, float(r2), True, None

    except Exception as e:
        print(f"  [WARNING] 4PL fit failed ({e}). Falling back to cubic spline.")
        # Fallback: cubic spline (requires sorted unique x)
        sort_idx = np.argsort(x)
        xs, ys = x[sort_idx], y[sort_idx]
        # Average duplicates for spline
        unique_x, avg_y = [], []
        i = 0
        while i < len(xs):
            j = i
            while j < len(xs) and xs[j] == xs[i]:
                j += 1
            unique_x.append(xs[i])
            avg_y.append(np.mean(ys[i:j]))
            i = j
        spline = CubicSpline(unique_x, avg_y)
        return None, None, False, spline

def interpolate_concentration(absorbance, params=None, spline=None,
                               x_min=0, x_max=2000):
    """Invert 4PL or spline to get concentration from absorbance."""
    if spline is not None:
        # Numerical root-finding on spline
        try:
            return float(brentq(lambda x: spline(x) - absorbance, x_min, x_max))
        except ValueError:
            return None  # outside range

    a, b, c, d = params
    try:
        # Analytical inversion: x = c * ((a-d)/(y-d) - 1)^(1/b)
        ratio = (a - d) / (absorbance - d) - 1.0
        if ratio <= 0:
            return None
        return float(c * ratio ** (1.0 / b))
    except (ZeroDivisionError, ValueError):
        return None

# ── file parsing ─────────────────────────────────────────────────────────────

def parse_well_id(s):
    """Normalize well ID: 'a1' -> 'A1', 'A01' -> 'A1'"""
    s = s.strip().upper()
    m = re.match(r'^([A-P])0*(\d+)$', s)
    if m:
        return m.group(1) + m.group(2)
    return s

def parse_plate_reader_file(filepath):
    """
    Auto-detect and parse plate reader export.
    Returns dict: {well_id: absorbance_value}
    """
    with open(filepath, 'r', errors='replace') as f:
        raw = f.read()

    lines = raw.splitlines()

    # Try to find the data block — look for rows containing well-like patterns
    well_abs = {}

    # Strategy 1: look for a column-format table (well, absorbance)
    for line in lines:
        parts = re.split(r'[\t,;]+', line.strip())
        if len(parts) >= 2:
            well_candidate = parts[0].strip().upper()
            if re.match(r'^[A-P]\d{1,2}$', well_candidate.replace('0', '')):
                try:
                    val = float(parts[1].replace(',', '.'))
                    well_abs[parse_well_id(well_candidate)] = val
                except ValueError:
                    pass

    if well_abs:
        return well_abs

    # Strategy 2: plate-grid layout (rows labeled A–H, columns 1–12)
    # Look for a header row with column numbers
    header_row_idx = None
    for i, line in enumerate(lines):
        parts = re.split(r'[\t,;]+', line.strip())
        nums = [p.strip() for p in parts]
        if len(nums) >= 6 and all(re.match(r'^\d+$', n) for n in nums[:6]):
            header_row_idx = i
            col_numbers = [int(n) for n in nums]
            break

    if header_row_idx is not None:
        for line in lines[header_row_idx + 1:]:
            parts = re.split(r'[\t,;]+', line.strip())
            if not parts:
                continue
            row_label = parts[0].strip().upper()
            if re.match(r'^[A-P]$', row_label):
                for j, val_str in enumerate(parts[1:]):
                    if j >= len(col_numbers):
                        break
                    try:
                        val = float(val_str.replace(',', '.'))
                        well_id = f"{row_label}{col_numbers[j]}"
                        well_abs[well_id] = val
                    except ValueError:
                        pass

    if well_abs:
        return well_abs

    # Strategy 3: single-column absorbance in well order (A1, A2, ... H12)
    values = []
    for line in lines:
        line = line.strip()
        try:
            val = float(line.replace(',', '.'))
            values.append(val)
        except ValueError:
            pass

    if values:
        rows = 'ABCDEFGH'
        for idx, val in enumerate(values[:96]):
            row = rows[idx // 12]
            col = (idx % 12) + 1
            well_abs[f"{row}{col}"] = val

    return well_abs

# ── well annotation parsing ───────────────────────────────────────────────────

def parse_standards_arg(s):
    """Parse 'A1:0,A2:0,B1:125,B2:125' -> {well: concentration}"""
    result = {}
    for item in s.split(','):
        item = item.strip()
        if ':' in item:
            well, conc = item.split(':', 1)
            result[parse_well_id(well)] = float(conc)
    return result

def parse_unknowns_arg(s):
    """Parse 'G1,G2,G3,H1' -> [G1, G2, G3, H1]"""
    return [parse_well_id(w.strip()) for w in s.split(',') if w.strip()]

# ── statistics ────────────────────────────────────────────────────────────────

def group_replicates(well_conc_map, well_abs_map):
    """Group wells by concentration, return averaged absorbances with CV%."""
    groups = defaultdict(list)
    for well, conc in well_conc_map.items():
        if well in well_abs_map:
            groups[conc].append(well_abs_map[well])

    result = []
    for conc in sorted(groups.keys()):
        vals = groups[conc]
        mean = np.mean(vals)
        std = np.std(vals, ddof=1) if len(vals) > 1 else 0.0
        cv = (std / mean * 100) if mean > 0 else 0.0
        result.append({
            'concentration': conc,
            'absorbances': vals,
            'mean_abs': mean,
            'cv_pct': cv,
            'n': len(vals)
        })
    return result

# ── plotting ──────────────────────────────────────────────────────────────────

def make_plot(std_data, unknown_results, params, spline, r2, units, output_path):
    fig, ax = plt.subplots(figsize=(7, 5))
    fig.patch.set_facecolor('#fafafa')
    ax.set_facecolor('#fafafa')

    # Standard curve points
    std_concs = [d['concentration'] for d in std_data]
    std_abs   = [d['mean_abs'] for d in std_data]
    ax.scatter(std_concs, std_abs, color='#2c5f8a', zorder=5, s=60,
               label='Standards', edgecolors='white', linewidths=0.8)

    # Error bars if replicates
    for d in std_data:
        if d['n'] > 1:
            ax.errorbar(d['concentration'], d['mean_abs'],
                        yerr=np.std(d['absorbances'], ddof=1),
                        fmt='none', color='#2c5f8a', capsize=3, linewidth=1)

    # Fitted curve
    x_range = np.linspace(0, max(std_concs) * 1.05, 300)
    if params is not None:
        y_fit = four_pl(x_range, *params)
        label = f'4PL fit  (R²={r2:.4f})'
    else:
        y_fit = spline(x_range)
        label = 'Cubic spline fit (4PL failed)'
    ax.plot(x_range, y_fit, color='#e05c1a', linewidth=1.8, label=label, zorder=3)

    # Unknown points
    unk_colors = plt.cm.tab10.colors
    for i, unk in enumerate(unknown_results):
        if unk['concentration'] is not None:
            c = unk_colors[i % len(unk_colors)]
            marker = 'D' if unk.get('extrapolated') else 's'
            ax.scatter(unk['concentration'], unk['mean_abs'],
                       color=c, marker=marker, s=70, zorder=6,
                       edgecolors='black', linewidths=0.6,
                       label=f"{unk['label']} ({unk['concentration']:.1f} {units})")

    ax.set_xlabel(f'Protein concentration ({units})', fontsize=11)
    ax.set_ylabel('Absorbance (blank-subtracted)', fontsize=11)
    ax.set_title('Protein Assay Standard Curve', fontsize=13, fontweight='bold')
    ax.legend(fontsize=8, loc='upper left', framealpha=0.8)
    ax.grid(True, linestyle='--', alpha=0.4)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"  Plot saved: {output_path}")

# ── main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='Protein assay 4PL quantification')
    parser.add_argument('--file', required=True, help='Path to plate reader export')
    parser.add_argument('--standards', required=True,
                        help='Well:concentration pairs, comma-separated. E.g. A1:0,A2:0,B1:125')
    parser.add_argument('--unknowns', required=True,
                        help='Unknown well IDs, comma-separated. E.g. G1,G2,G3')
    parser.add_argument('--output-dir', default='./output')
    parser.add_argument('--units', default='ug/mL')
    parser.add_argument('--unknown-labels', default='',
                        help='Optional sample labels for unknowns, comma-separated')
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    # 1. Parse file
    print(f"\n[1] Parsing file: {args.file}")
    well_abs = parse_plate_reader_file(args.file)
    print(f"    Found {len(well_abs)} wells with absorbance values.")
    if not well_abs:
        print("ERROR: Could not parse any well data. Check file format.")
        sys.exit(1)

    # 2. Parse annotations
    std_well_conc = parse_standards_arg(args.standards)
    unk_wells = parse_unknowns_arg(args.unknowns)
    unk_labels = [l.strip() for l in args.unknown_labels.split(',')] if args.unknown_labels else []

    print(f"    Standards: {len(std_well_conc)} wells | Unknowns: {len(unk_wells)} wells")

    # 3. Blank subtraction
    blank_abs_vals = [well_abs[w] for w, c in std_well_conc.items()
                      if c == 0 and w in well_abs]
    blank_mean = np.mean(blank_abs_vals) if blank_abs_vals else 0.0
    print(f"\n[2] Blank absorbance: {blank_mean:.4f} (mean of {len(blank_abs_vals)} blank wells)")

    if blank_mean > 0.3:
        print("    [WARNING] High blank absorbance — possible contamination.")

    corrected = {w: v - blank_mean for w, v in well_abs.items()}

    # 4. Group standards by concentration
    std_data = group_replicates(std_well_conc, corrected)

    for d in std_data:
        flag = " *** HIGH CV" if d['cv_pct'] > 10 else ""
        print(f"    STD {d['concentration']:>8.1f} {args.units}: "
              f"mean={d['mean_abs']:.4f}  CV={d['cv_pct']:.1f}%{flag}")

    # 5. Fit curve
    print(f"\n[3] Fitting 4PL curve...")
    fit_concs = [d['concentration'] for d in std_data if d['concentration'] > 0]
    fit_abs   = [d['mean_abs']       for d in std_data if d['concentration'] > 0]

    params, r2, success, spline = fit_4pl(fit_concs, fit_abs)

    if success:
        a, b, c, d = params
        print(f"    4PL parameters: a={a:.4f}  b={b:.4f}  c={c:.4f}  d={d:.4f}")
        print(f"    R² = {r2:.5f}" + ("" if r2 >= 0.99 else "  [WARNING: R² < 0.99 — check standards]"))
    else:
        print("    Using cubic spline fallback.")
        r2 = None

    std_min = min(c for c in std_well_conc.values() if c > 0)
    std_max = max(std_well_conc.values())

    # 6. Interpolate unknowns
    print(f"\n[4] Interpolating unknowns (detection range: {std_min}–{std_max} {args.units})")
    unk_groups = defaultdict(list)
    for i, well in enumerate(unk_wells):
        label = unk_labels[i] if i < len(unk_labels) else f"Unk-{i+1}"
        if well in corrected:
            unk_groups[label].append({'well': well, 'abs': corrected[well]})
        else:
            print(f"    [WARNING] Well {well} not found in data — skipping.")

    unknown_results = []
    for label, wells in unk_groups.items():
        mean_abs = np.mean([w['abs'] for w in wells])
        std_abs  = np.std([w['abs'] for w in wells], ddof=1) if len(wells) > 1 else 0.0
        cv       = (std_abs / mean_abs * 100) if mean_abs > 0 else 0.0
        conc     = interpolate_concentration(mean_abs, params=params, spline=spline,
                                              x_min=std_min, x_max=std_max * 2)

        extrapolated = conc is not None and (conc < std_min or conc > std_max)
        flag = ""
        if conc is None:
            flag = "[OUTSIDE RANGE]"
        elif extrapolated:
            flag = "[EXTRAPOLATED]"
        elif cv > 10:
            flag = "[HIGH CV]"

        unknown_results.append({
            'label': label,
            'wells': [w['well'] for w in wells],
            'mean_abs': mean_abs,
            'cv_pct': cv,
            'concentration': conc,
            'extrapolated': extrapolated,
            'flag': flag
        })

        wells_str = ','.join(w['well'] for w in wells)
        conc_str = f"{conc:.2f}" if conc is not None else "N/A"
        print(f"    {label:10s} [{wells_str}]  abs={mean_abs:.4f}  "
              f"CV={cv:.1f}%  conc={conc_str} {args.units}  {flag}")

    # 7. Plot
    print(f"\n[5] Generating plot...")
    plot_path = os.path.join(args.output_dir, 'standard_curve.png')
    make_plot(std_data, unknown_results, params, spline, r2, args.units, plot_path)

    # 8. Export CSV
    csv_path = os.path.join(args.output_dir, 'results.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Sample', 'Wells', 'Mean_Absorbance', 'CV_pct',
                         f'Concentration_{args.units}', 'Flag'])
        for unk in unknown_results:
            writer.writerow([
                unk['label'],
                ';'.join(unk['wells']),
                f"{unk['mean_abs']:.5f}",
                f"{unk['cv_pct']:.2f}",
                f"{unk['concentration']:.3f}" if unk['concentration'] is not None else "N/A",
                unk['flag']
            ])
    print(f"  Results CSV saved: {csv_path}")

    # 9. Fit summary
    summary_path = os.path.join(args.output_dir, 'fit_summary.txt')
    with open(summary_path, 'w') as f:
        f.write("=== Protein Assay 4PL Fit Summary ===\n\n")
        f.write(f"Input file: {args.file}\n")
        f.write(f"Blank mean absorbance: {blank_mean:.4f}\n")
        f.write(f"Standard curve range: {std_min}–{std_max} {args.units}\n\n")
        if success:
            a, b, c, d_ = params
            f.write(f"Curve model: 4-Parameter Logistic\n")
            f.write(f"  a (bottom asymptote) = {a:.5f}\n")
            f.write(f"  b (Hill slope)       = {b:.5f}\n")
            f.write(f"  c (EC50)             = {c:.5f}\n")
            f.write(f"  d (top asymptote)    = {d_:.5f}\n")
            f.write(f"  R²                   = {r2:.6f}\n")
        else:
            f.write("Curve model: Cubic spline (4PL fit failed)\n")
        f.write(f"\nUnknown samples: {len(unknown_results)}\n")
        for unk in unknown_results:
            c_str = f"{unk['concentration']:.3f}" if unk['concentration'] is not None else "N/A"
            f.write(f"  {unk['label']}: {c_str} {args.units}  {unk['flag']}\n")
    print(f"  Fit summary saved: {summary_path}")

    print("\n✓ Analysis complete.\n")

if __name__ == '__main__':
    main()
