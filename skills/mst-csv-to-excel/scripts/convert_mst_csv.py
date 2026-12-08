"""
Convert NanoTemper MST instrument CSV exports to formatted Excel workbooks.

Usage:
    python convert_mst_csv.py <input.csv> <output.xlsx>
"""

import sys
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table, TableStyleInfo

CONC_ORDER = [
    1e-4, 5e-5, 2.5e-5, 1.25e-5, 6.25e-6, 3.125e-6,
    1.5625e-6, 7.8125e-7, 3.90625e-7, 1.953125e-7,
    9.765625e-8, 4.8828125e-8, 2.44140625e-8,
    1.220703125e-8, 6.103515625e-9, 3.0517578125e-9,
]


def snap_to_standard(val, standards, tol=0.01):
    for s in standards:
        if abs(val - s) / s < tol:
            return s
    return val


def style_sheet(ws, df, table_name, header_color):
    header_font = Font(name='Arial', bold=True, size=10, color='FFFFFF')
    header_fill = PatternFill('solid', start_color=header_color)
    header_align = Alignment(horizontal='center', vertical='center', wrap_text=True)
    data_font = Font(name='Arial', size=10)
    center_align = Alignment(horizontal='center', vertical='center')

    for col_idx, col_name in enumerate(df.columns, 1):
        cell = ws.cell(row=1, column=col_idx, value=col_name)
        cell.font = header_font
        cell.fill = header_fill
        cell.alignment = header_align

    for row_idx, row in enumerate(df.itertuples(index=False), 2):
        for col_idx, value in enumerate(row, 1):
            cell = ws.cell(row=row_idx, column=col_idx, value=value)
            cell.font = data_font
            cell.alignment = center_align

    last_col = get_column_letter(len(df.columns))
    last_row = len(df) + 1
    tbl = Table(displayName=table_name, ref=f"A1:{last_col}{last_row}")
    tbl.tableStyleInfo = TableStyleInfo(
        name="TableStyleMedium9",
        showRowStripes=True,
        showColumnStripes=False,
        showFirstColumn=False,
        showLastColumn=False,
    )
    ws.add_table(tbl)
    ws.row_dimensions[1].height = 35
    ws.freeze_panes = 'A2'

    for col_idx, col_name in enumerate(df.columns, 1):
        col_letter = get_column_letter(col_idx)
        max_len = max(len(str(col_name)), df.iloc[:, col_idx - 1].astype(str).str.len().max())
        ws.column_dimensions[col_letter].width = min(max_len + 4, 32)


def convert(csv_path, out_path):
    df = pd.read_csv(csv_path, sep=';', encoding='utf-8-sig')

    # --- Raw pivot table ---
    raw = df[['Ligand Concentration [M]', 'Fnorm [‰]', 'Replicate Index', 'Is Outlier']].dropna(
        subset=['Ligand Concentration [M]', 'Fnorm [‰]']
    ).copy()
    raw['conc_snapped'] = raw['Ligand Concentration [M]'].apply(
        lambda v: snap_to_standard(v, CONC_ORDER)
    )
    raw['Replicate Index'] = raw['Replicate Index'].astype(int)

    pivot = raw.pivot_table(
        index='conc_snapped',
        columns='Replicate Index',
        values='Fnorm [‰]',
        aggfunc='first',
    )
    pivot.columns = [f'Fnorm Replicate {int(c)} [‰]' for c in pivot.columns]
    pivot = pivot.reindex(CONC_ORDER)
    pivot.index.name = 'Ligand Concentration [M]'
    pivot = pivot.reset_index()

    # --- Averaged table ---
    avg_cols = [
        'Ligand Concentration [M] (averaged)',
        'AveragedFnorm [‰]',
        'Stdev',
    ]
    avg_df = df[avg_cols].dropna(
        subset=['Ligand Concentration [M] (averaged)', 'AveragedFnorm [‰]']
    ).reset_index(drop=True)

    # --- Build workbook ---
    wb = openpyxl.Workbook()

    ws_raw = wb.active
    ws_raw.title = 'Raw Values'
    style_sheet(ws_raw, pivot, 'RawValues', '1F4E79')

    ws_avg = wb.create_sheet('Averaged Values')
    style_sheet(ws_avg, avg_df, 'AveragedValues', '375623')

    wb.save(out_path)
    print(f"Saved: {out_path}")


if __name__ == '__main__':
    if len(sys.argv) != 3:
        print("Usage: python convert_mst_csv.py <input.csv> <output.xlsx>")
        sys.exit(1)
    convert(sys.argv[1], sys.argv[2])
