#CONVERT ALIGNMENT AND GROUPING CSV TO EXCEL FILE
from pathlib import Path
import pandas as pd
from openpyxl.formatting.rule import ColorScaleRule
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

# ==============================================================================
# USER INPUTS — VERIFY THESE FILE PATHS
# ==============================================================================
RESULTS_DIR = Path(r"/user/bdn2/Vertebrate_scripts_127/127_results")

GROUPS_CSV = RESULTS_DIR / ".csv"
ASSIGNMENTS_CSV = RESULTS_DIR / ".csv"
MATRIX_CSV = RESULTS_DIR / ".csv"
SUMMARY_CSV = RESULTS_DIR / ".csv"

OUTPUT_XLSX = RESULTS_DIR / ".xlsx"
# ==============================================================================
# NO INPUTS OR EDITS BEYOND THIS POINT
# ==============================================================================

HEADER_FILL = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
HEADER_FONT = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
ALT_FILL = PatternFill(start_color="EEF3F8", end_color="EEF3F8", fill_type="solid")
ANCHOR_FONT = Font(name="Calibri", size=10, bold=True)
MONO_FONT = Font(name="Courier New", size=10)
MONO_BOLD = Font(name="Courier New", size=10, bold=True)
THIN_BORDER = Border(
    left=Side(style="thin", color="D9D9D9"),
    right=Side(style="thin", color="D9D9D9"),
    top=Side(style="thin", color="D9D9D9"),
    bottom=Side(style="thin", color="D9D9D9"),
)


def style_header_and_widths(ws, df: pd.DataFrame, max_col_width: int = 48, freeze: str = "A2") -> None:
    """Style header row, freeze panes, enable filters, and auto-fit column widths."""
    ws.freeze_panes = freeze
    ws.auto_filter.ref = ws.dimensions

    for col_idx in range(1, ws.max_column + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for col_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(col_idx)
        # Estimate width from header + up to first 200 rows for speed
        sample_vals = df[col_name].iloc[:200].astype(str).tolist()
        max_len = max([len(str(col_name))] + [len(v) for v in sample_vals])
        ws.column_dimensions[col_letter].width = min(max(max_len + 3, 10), max_col_width)


def write_matched_groups_sheet(writer: pd.ExcelWriter, path: Path) -> None:
    df = pd.read_csv(path)
    sheet = "Matched_Groups"
    df.to_excel(writer, sheet_name=sheet, index=False)
    ws = writer.sheets[sheet]

    style_header_and_widths(ws, df, max_col_width=55, freeze="A2")

    p_cols = {"max_pairwise_pvalue", "mean_pairwise_pvalue"}
    sci_cols = {"group_fisher_pvalue"}
    pct_cols = {"min_pairwise_identity"}

    for col_idx, col_name in enumerate(df.columns, start=1):
        for row_idx in range(2, ws.max_row + 1):
            c = ws.cell(row=row_idx, column=col_idx)
            c.border = THIN_BORDER
            if col_name in p_cols:
                c.number_format = "0.0000"
            elif col_name in sci_cols:
                c.number_format = "0.00E+00"
            elif col_name in pct_cols:
                c.number_format = "0.0%"
            elif col_name == "motifs":
                c.alignment = Alignment(wrap_text=True, vertical="top")

    print(f"Added sheet '{sheet}' ({len(df)} groups)")


def write_positioned_alignments_sheet(writer: pd.ExcelWriter, path: Path) -> None:
    df = pd.read_csv(path)
    sheet = "Positioned_Alignments"
    df.to_excel(writer, sheet_name=sheet, index=False)
    ws = writer.sheets[sheet]

    style_header_and_widths(ws, df, max_col_width=45, freeze="A2")

    col_names = list(df.columns)
    seq_cols = {col_names.index(c) + 1 for c in ("positioned_sequence", "oriented_sequence") if c in col_names}
    p_cols = {col_names.index(c) + 1 for c in ("adj_pvalue_to_anchor",) if c in col_names}
    pct_cols = {col_names.index(c) + 1 for c in ("identity_to_anchor",) if c in col_names}
    anchor_col = (col_names.index("is_anchor") + 1) if "is_anchor" in col_names else None
    group_col = (col_names.index("group_id") + 1) if "group_id" in col_names else None

    # Widen positioned_sequence enough so full aligned motifs are visible
    for col_idx in seq_cols:
        col_letter = get_column_letter(col_idx)
        max_seq_len = int(df.iloc[:, col_idx - 1].astype(str).str.len().max() or 12)
        ws.column_dimensions[col_letter].width = max(ws.column_dimensions[col_letter].width, max_seq_len + 4)

    current_group = None
    use_alt = False

    for row_idx in range(2, ws.max_row + 1):
        if group_col is not None:
            g_val = ws.cell(row=row_idx, column=group_col).value
            if g_val != current_group:
                current_group = g_val
                use_alt = not use_alt

        is_anchor = bool(ws.cell(row=row_idx, column=anchor_col).value) if anchor_col else False

        for col_idx in range(1, ws.max_column + 1):
            c = ws.cell(row=row_idx, column=col_idx)
            c.border = THIN_BORDER
            if use_alt:
                c.fill = ALT_FILL

            if col_idx in seq_cols:
                c.font = MONO_BOLD if is_anchor else MONO_FONT
                c.alignment = Alignment(horizontal="left", vertical="center")
            elif is_anchor:
                c.font = ANCHOR_FONT

            if col_idx in p_cols:
                c.number_format = "0.0000"
            elif col_idx in pct_cols:
                c.number_format = "0.0%"

    print(f"Added sheet '{sheet}' ({len(df)} motif rows)")


def write_pvalue_matrix_sheet(writer: pd.ExcelWriter, path: Path) -> None:
    df = pd.read_csv(path, index_col=0)
    sheet = "PValue_Matrix"
    df.to_excel(writer, sheet_name=sheet, index=True)
    ws = writer.sheets[sheet]

    ws.freeze_panes = "B2"  # Freeze top Motif ID row and left Motif ID column

    # Style header row & index column
    for col_idx in range(1, ws.max_column + 1):
        c = ws.cell(row=1, column=col_idx)
        c.fill = HEADER_FILL
        c.font = HEADER_FONT
        c.alignment = Alignment(horizontal="center", vertical="center")

    for row_idx in range(2, ws.max_row + 1):
        c = ws.cell(row=row_idx, column=1)
        c.font = Font(name="Calibri", size=10, bold=True)

    # Set column widths
    idx_width = max([len(str(i)) for i in df.index[:200]] + [12]) + 3
    ws.column_dimensions["A"].width = min(idx_width, 30)
    for col_idx in range(2, ws.max_column + 1):
        col_letter = get_column_letter(col_idx)
        ws.column_dimensions[col_letter].width = 10

    # Format numbers to 4 decimals
    for row_idx in range(2, ws.max_row + 1):
        for col_idx in range(2, ws.max_column + 1):
            ws.cell(row=row_idx, column=col_idx).number_format = "0.0000"

    # Blue (low p = 0.0) -> White (0.5) -> Red (high p = 1.0)
    end_col = get_column_letter(ws.max_column)
    end_row = ws.max_row
    color_rule = ColorScaleRule(
        start_type="num", start_value=0.0, start_color="2166AC",
        mid_type="num",   mid_value=0.5,   mid_color="FFFFFF",
        end_type="num",   end_value=1.0,   end_color="B2182B",
    )
    ws.conditional_formatting.add(f"B2:{end_col}{end_row}", color_rule)

    print(f"Added sheet '{sheet}' ({df.shape[0]} x {df.shape[1]})")


def write_pairwise_summary_sheet(writer: pd.ExcelWriter, path: Path) -> None:
    df = pd.read_csv(path)
    # Drop multiline ASCII diagram column so rows stay compact in Excel
    if "alignment" in df.columns:
        df = df.drop(columns=["alignment"])

    sheet = "Pairwise_Summary"
    df.to_excel(writer, sheet_name=sheet, index=False)
    ws = writer.sheets[sheet]

    style_header_and_widths(ws, df, max_col_width=32, freeze="A2")

    # Apply column-level number formats (fast even for 25,000+ rows)
    for col_idx, col_name in enumerate(df.columns, start=1):
        col_letter = get_column_letter(col_idx)
        if col_name == "adj_pvalue":
            ws.column_dimensions[col_letter].number_format = "0.0000"
        elif col_name == "raw_pvalue":
            ws.column_dimensions[col_letter].number_format = "0.00E+00"
        elif col_name == "identity":
            ws.column_dimensions[col_letter].number_format = "0.0%"

    print(f"Added sheet '{sheet}' ({len(df)} pairs)")


def main() -> None:
    OUTPUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    sheets_written = 0

    with pd.ExcelWriter(OUTPUT_XLSX, engine="openpyxl") as writer:
        if GROUPS_CSV.exists():
            write_matched_groups_sheet(writer, GROUPS_CSV)
            sheets_written += 1
        else:
            print(f"Skipped Matched_Groups (file not found: {GROUPS_CSV})")

        if ASSIGNMENTS_CSV.exists():
            write_positioned_alignments_sheet(writer, ASSIGNMENTS_CSV)
            sheets_written += 1
        else:
            print(f"Skipped Positioned_Alignments (file not found: {ASSIGNMENTS_CSV})")

        if MATRIX_CSV.exists():
            write_pvalue_matrix_sheet(writer, MATRIX_CSV)
            sheets_written += 1
        else:
            print(f"Skipped PValue_Matrix (file not found: {MATRIX_CSV})")

        if SUMMARY_CSV.exists():
            write_pairwise_summary_sheet(writer, SUMMARY_CSV)
            sheets_written += 1
        else:
            print(f"Skipped Pairwise_Summary (file not found: {SUMMARY_CSV})")

    if sheets_written == 0:
        raise FileNotFoundError("No input CSV files were found to export.")

    print(f"\nExcel workbook saved successfully:\n  {OUTPUT_XLSX}")


if __name__ == "__main__":
    main()
