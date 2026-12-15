r"""
================================================================================
SCRIPT NAME: align_transfac_motifs.py

WHAT THIS SCRIPT DOES:
    1. Reads a merged TRANSFAC file containing transcription factor binding
       site (TFBS) motifs and keeps ALL motifs and ALL original metadata and
       matrix information from the input file (no motif filtering).
    2. Computes both Forward (FWD) and Reverse-Complement (REV) Position
       Probability Matrices (PPMs) and IUPAC consensus sequences for each motif.
    3. Performs an ungapped sliding-window alignment of EVERY motif (both FWD
       and REV orientations) against ALL other motifs in the file, scoring
       alignments by column-wise Pearson Correlation Coefficient (PCC).
    4. Builds an empirical column-pair null distribution from the dataset and
       uses 1D Dynamic Programming (convolution) to calculate a p-value for
       every alignment (along with offset-adjusted p-values and BH FDR q-values).
    5. Keeps 100% of all motifs, all alignments, and all scores—making NO
       filtering or retention decisions—and outputs easy-to-read files showing
       visual sequence alignments, generating script info, and date/time stamps.
    6. Creates an Excel (.xlsx) companion file for EVERY generated output file
       (automatically splitting across numbered Excel tabs if >1,000,000 rows):
         - <prefix>_alignments_summary_<TIMESTAMP>.tsv  & .xlsx
         - <prefix>_alignments_visual_<TIMESTAMP>.txt   & .xlsx
         - <prefix>_input_motifs_all_<TIMESTAMP>.txt    & .xlsx
         - <prefix>_summary_report_<TIMESTAMP>.txt      & .xlsx

USER INPUTS REQUIRED (TYPES & EXAMPLES):
    You can provide these inputs in THREE ways (in order of priority):
      A) Command-Line Arguments (recommended for HPC/SLURM)
      B) Direct In-Script Inputs (edit the DIRECT_* variables below if CLI
         arguments are not possible)
      C) Interactive Prompts (if run in a terminal with no CLI args and blank
         DIRECT_* variables)

    1. Input Merged TRANSFAC File Pathway (Type: String - File Path)
       - Flag: -i / --input  (or DIRECT_INPUT_FILE in script)
       - Examples:
           * Linux / HPC : /user/bdn2/Vertebrate_output_1215/merged.transfac
           * Windows     : C:\Users\username\Documents\merged.transfac

    2. Output Directory Pathway (Type: String - Folder Path)
       - Flag: -o / --output  (or DIRECT_OUTPUT_DIR in script)
       - Examples:
           * Linux / HPC : /user/bdn2/Vertebrate_output_1215
           * Windows     : C:\Users\username\Documents\alignment_results

    3. Minimum Motif Overlap Length (Type: Integer - Optional, Default: 4)
       - Flag: -m / --min-overlap  (or DIRECT_MIN_OVERLAP in script)

    4. Output Filename Prefix (Type: String - Optional, Default: transfac)
       - Flag: --prefix  (or DIRECT_PREFIX in script)

DEPENDENCIES:
    - Python 3.10+
    - openpyxl (for generating .xlsx Excel files): pip install openpyxl
================================================================================
"""

import argparse
import math
import random
import sys
from array import array
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

try:
    import openpyxl
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    OPENPYXL_AVAILABLE = True
except ImportError:
    OPENPYXL_AVAILABLE = False


# ==============================================================================
# DIRECT USER INPUTS (Use this section if command-line arguments aren't possible)
# Fill in your paths/settings below. Leave DIRECT_INPUT_FILE and DIRECT_OUTPUT_DIR
# as "" to use command-line arguments or interactive terminal prompts instead.
# ==============================================================================
DIRECT_INPUT_FILE = "/user/bdn2/Vertebrate_output_1215/vertebrate_transfac_merged_2026-12-15_11-41-28.transfac"
DIRECT_OUTPUT_DIR = "/user/bdn2/Vertebrate_output_1215"
DIRECT_MIN_OVERLAP = 4       # Integer (Default: 4)
DIRECT_PREFIX = "transfac"   # String  (Default: "transfac")
# ==============================================================================


PCC_SCALE = 100
PCC_OFFSET = 100
NUM_BINS = 2 * PCC_OFFSET + 1
EXCEL_ROWS_PER_SHEET = 1_000_000  # Safely under Excel's 1,048,576-row limit per tab

IUPAC_MAP = {
    frozenset(["A"]): "A",
    frozenset(["C"]): "C",
    frozenset(["G"]): "G",
    frozenset(["T"]): "T",
    frozenset(["A", "G"]): "R",
    frozenset(["C", "T"]): "Y",
    frozenset(["A", "C"]): "M",
    frozenset(["G", "T"]): "K",
    frozenset(["C", "G"]): "S",
    frozenset(["A", "T"]): "W",
    frozenset(["C", "G", "T"]): "B",
    frozenset(["A", "G", "T"]): "D",
    frozenset(["A", "C", "T"]): "H",
    frozenset(["A", "C", "G"]): "V",
    frozenset(["A", "C", "G", "T"]): "N",
}


@dataclass(slots=True)
class Motif:
    index: int
    display_id: str
    accession: str
    motif_id: str
    name_desc: str
    metadata_summary: str
    raw_block: str
    ppm_fwd: list[tuple[float, float, float, float]]
    ppm_rev: list[tuple[float, float, float, float]]
    norm_fwd: list[tuple[float, float, float, float]]
    norm_rev: list[tuple[float, float, float, float]]
    consensus_fwd: str
    consensus_rev: str

    @property
    def length(self) -> int:
        return len(self.ppm_fwd)


@dataclass(slots=True)
class AlignmentResult:
    query: Motif
    target: Motif
    query_orientation: str
    target_orientation: str
    best_offset: int
    overlap_len: int
    mean_pcc: float
    total_score: float
    p_value: float
    offset_adj_p_value: float
    fdr_q_value: float


def clean_path(raw_input: str) -> Path:
    return Path(raw_input.strip().strip('"').strip("'")).expanduser()


def row_to_iupac(probs: tuple[float, float, float, float]) -> str:
    bases = ["A", "C", "G", "T"]
    ranked = sorted(zip(bases, probs), key=lambda x: x[1], reverse=True)
    top_base, top_val = ranked[0]
    second_val = ranked[1][1]

    if top_val >= 0.50 and (second_val == 0 or top_val >= 2.0 * second_val):
        return top_base

    chosen = {b for b, val in ranked if val >= 0.25}
    if not chosen:
        chosen = {top_base}
    if len(chosen) == 1 and top_val < 0.50 and second_val >= 0.20:
        chosen.add(ranked[1][0])

    return IUPAC_MAP.get(frozenset(chosen), "N")


def normalize_row_for_pcc(
    probs: tuple[float, float, float, float]
) -> tuple[float, float, float, float]:
    centered = [p - 0.25 for p in probs]
    norm = math.sqrt(sum(c * c for c in centered))
    if norm < 1e-12:
        return (0.0, 0.0, 0.0, 0.0)
    return (
        centered[0] / norm,
        centered[1] / norm,
        centered[2] / norm,
        centered[3] / norm,
    )


def reverse_complement_ppm(
    ppm: list[tuple[float, float, float, float]]
) -> list[tuple[float, float, float, float]]:
    return [(row[3], row[2], row[1], row[0]) for row in reversed(ppm)]


def _is_matrix_row(parts: list[str]) -> bool:
    if len(parts) < 5:
        return False
    row_num = parts[0].rstrip(":.")
    if not row_num.isdigit():
        return False
    try:
        for val in parts[1:5]:
            float(val)
        return True
    except ValueError:
        return False


def parse_transfac_file(input_path: Path) -> tuple[list[str], list[Motif]]:
    """
    Parse ALL motifs from a merged TRANSFAC file while preserving all original
    file-level header lines and every motif's full raw block.
    """
    with open(input_path, "r", encoding="utf-8", errors="replace") as f:
        raw_lines = f.read().splitlines()

    file_header_lines: list[str] = []
    blocks: list[list[str]] = []
    current_block: list[str] = []
    seen_first_motif_tag = False
    saw_matrix_in_current = False

    motif_start_tags = {"AC", "ID", "NA", "DE", "P0", "PO"}

    for line in raw_lines:
        stripped = line.strip()
        parts = stripped.split()
        first_token = parts[0].upper() if parts else ""

        if not seen_first_motif_tag and first_token not in motif_start_tags:
            if stripped.startswith("#") or stripped.startswith("//") or not stripped:
                file_header_lines.append(line)
                continue

        if first_token in motif_start_tags:
            seen_first_motif_tag = True

        # Safeguard: if a new AC/ID appears after matrix rows even without '//', split block
        if saw_matrix_in_current and first_token in {"AC", "ID"} and current_block:
            if any(x.strip() and x.strip() != "//" for x in current_block):
                blocks.append(current_block)
            current_block = []
            saw_matrix_in_current = False

        if first_token in {"P0", "PO"} or _is_matrix_row(parts):
            saw_matrix_in_current = True

        current_block.append(line)
        if stripped == "//":
            if any(x.strip() and x.strip() != "//" for x in current_block):
                blocks.append(current_block)
            current_block = []
            saw_matrix_in_current = False

    if any(x.strip() and x.strip() != "//" for x in current_block):
        blocks.append(current_block)

    motifs: list[Motif] = []
    used_display_ids: dict[str, int] = {}

    for block_idx, block in enumerate(blocks, start=1):
        accession = "N/A"
        motif_id = "N/A"
        name_parts: list[str] = []
        meta_items: list[str] = []
        ppm_fwd: list[tuple[float, float, float, float]] = []
        in_matrix = False

        for line in block:
            stripped = line.strip()
            if not stripped or stripped == "//":
                in_matrix = False
                continue

            parts = stripped.split()
            tag = parts[0].upper()

            if tag in {"P0", "PO"}:
                in_matrix = True
                continue

            if in_matrix or _is_matrix_row(parts):
                if _is_matrix_row(parts):
                    in_matrix = True
                    vals = [float(parts[1]), float(parts[2]), float(parts[3]), float(parts[4])]
                    row_sum = sum(vals)
                    if row_sum > 0:
                        probs = (
                            vals[0] / row_sum,
                            vals[1] / row_sum,
                            vals[2] / row_sum,
                            vals[3] / row_sum,
                        )
                    else:
                        probs = (0.25, 0.25, 0.25, 0.25)
                    ppm_fwd.append(probs)
                    continue
                else:
                    in_matrix = False

            rest = stripped[len(parts[0]) :].strip()
            if tag == "AC" and rest:
                accession = rest
                meta_items.append(f"AC={rest}")
            elif tag == "ID" and rest:
                motif_id = rest
                meta_items.append(f"ID={rest}")
            elif tag in {"NA", "DE", "BF"} and rest:
                name_parts.append(f"{tag}: {rest}")
                meta_items.append(f"{tag}={rest}")
            elif tag != "XX" and rest:
                meta_items.append(f"{tag}={rest}")

        if not ppm_fwd:
            print(
                f"[WARNING] Block #{block_idx} (AC={accession}, ID={motif_id}) "
                f"contained no numeric matrix rows and could not be aligned."
            )
            continue

        idx = len(motifs) + 1
        base_label = (
            motif_id
            if motif_id != "N/A"
            else (accession if accession != "N/A" else f"Motif_{idx}")
        )
        if base_label in used_display_ids:
            used_display_ids[base_label] += 1
            display_id = f"{base_label}_#{idx}"
        else:
            used_display_ids[base_label] = 1
            display_id = base_label

        ppm_rev = reverse_complement_ppm(ppm_fwd)
        norm_fwd = [normalize_row_for_pcc(r) for r in ppm_fwd]
        norm_rev = [normalize_row_for_pcc(r) for r in ppm_rev]
        consensus_fwd = "".join(row_to_iupac(r) for r in ppm_fwd)
        consensus_rev = "".join(row_to_iupac(r) for r in ppm_rev)

        motifs.append(
            Motif(
                index=idx,
                display_id=display_id,
                accession=accession,
                motif_id=motif_id,
                name_desc=" | ".join(name_parts) if name_parts else "N/A",
                metadata_summary="; ".join(meta_items) if meta_items else "N/A",
                raw_block="\n".join(block),
                ppm_fwd=ppm_fwd,
                ppm_rev=ppm_rev,
                norm_fwd=norm_fwd,
                norm_rev=norm_rev,
                consensus_fwd=consensus_fwd,
                consensus_rev=consensus_rev,
            )
        )

    return file_header_lines, motifs


def dot_pcc(u: tuple[float, float, float, float], v: tuple[float, float, float, float]) -> float:
    r = u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3]
    if r > 1.0:
        return 1.0
    if r < -1.0:
        return -1.0
    return r


def build_dp_survival_tables(motifs: list[Motif], max_overlap: int) -> dict[int, list[float]]:
    all_cols = [col for m in motifs for col in m.norm_fwd]

    if len(all_cols) < 30:
        rng_aug = random.Random(42)
        for _ in range(50):
            raw = [rng_aug.random() ** 2 for _ in range(4)]
            s = sum(raw)
            probs = (raw[0] / s, raw[1] / s, raw[2] / s, raw[3] / s)
            all_cols.append(normalize_row_for_pcc(probs))

    counts = [0] * NUM_BINS
    num_cols = len(all_cols)
    rng = random.Random(42)

    if num_cols <= 200:
        for c1 in all_cols:
            for c2 in all_cols:
                r = dot_pcc(c1, c2)
                b = max(0, min(NUM_BINS - 1, int(round((r + 1.0) * PCC_SCALE))))
                counts[b] += 1
    else:
        sample_size = 40000
        for _ in range(sample_size):
            c1 = all_cols[rng.randrange(num_cols)]
            c2 = all_cols[rng.randrange(num_cols)]
            r = dot_pcc(c1, c2)
            b = max(0, min(NUM_BINS - 1, int(round((r + 1.0) * PCC_SCALE))))
            counts[b] += 1

    total_pairs = sum(counts)
    single_dist = [c / total_pairs for c in counts]
    nonzero_single = [(idx, prob) for idx, prob in enumerate(single_dist) if prob > 0.0]

    survival_tables: dict[int, list[float]] = {}
    current_dist = single_dist[:]

    for w in range(1, max_overlap + 1):
        if w > 1:
            next_len = w * (NUM_BINS - 1) + 1
            next_dist = [0.0] * next_len
            for idx1, p1 in enumerate(current_dist):
                if p1 == 0.0:
                    continue
                for idx2, p2 in nonzero_single:
                    next_dist[idx1 + idx2] += p1 * p2
            current_dist = next_dist

        sf = [0.0] * len(current_dist)
        running = 0.0
        for idx in range(len(current_dist) - 1, -1, -1):
            running += current_dist[idx]
            sf[idx] = min(1.0, running)
        survival_tables[w] = sf

    return survival_tables


def build_visual_strings(
    q_cons: str,
    t_cons: str,
    q_norm: list[tuple[float, float, float, float]],
    t_norm: list[tuple[float, float, float, float]],
    offset: int,
) -> tuple[str, str, str, str, int]:
    q_pad = max(0, offset)
    t_pad = max(0, -offset)
    total_width = max(q_pad + len(q_cons), t_pad + len(t_cons))

    q_chars = [" "] * total_width
    t_chars = [" "] * total_width
    m_chars = [" "] * total_width

    for i, ch in enumerate(q_cons):
        q_chars[q_pad + i] = ch
    for j, ch in enumerate(t_cons):
        t_chars[t_pad + j] = ch

    exact_matches = 0
    for pos in range(total_width):
        qi = pos - q_pad
        tj = pos - t_pad
        if 0 <= qi < len(q_cons) and 0 <= tj < len(t_cons):
            r = dot_pcc(q_norm[qi], t_norm[tj])
            if q_cons[qi] == t_cons[tj] and q_cons[qi] != "N":
                exact_matches += 1
                m_chars[pos] = "|"
            elif r >= 0.75:
                m_chars[pos] = "|"
            elif r >= 0.40:
                m_chars[pos] = ":"
            elif r >= 0.10:
                m_chars[pos] = "."
            else:
                m_chars[pos] = " "

    q_line = "".join(q_chars)
    m_line = "".join(m_chars)
    t_line = "".join(t_chars)
    block = f"Query : {q_line}\nMatch : {m_line}\nTarget: {t_line}"
    return q_line, m_line, t_line, block, exact_matches


def get_alignment_visuals(res: AlignmentResult) -> tuple[str, str, str, str, int]:
    """Compute visual strings on-the-fly during file writing to keep RAM low."""
    q_norm = res.query.norm_fwd if res.query_orientation == "FWD" else res.query.norm_rev
    q_cons = res.query.consensus_fwd if res.query_orientation == "FWD" else res.query.consensus_rev
    return build_visual_strings(
        q_cons, res.target.consensus_fwd, q_norm, res.target.norm_fwd, res.best_offset
    )


def align_all_motifs(
    motifs: list[Motif],
    min_overlap: int,
    survival_tables: dict[int, list[float]],
) -> tuple[list[AlignmentResult], int, int]:
    """
    Align EVERY motif (both FWD and REV) against ALL other motifs.
    No alignments or motifs are filtered out or dropped.
    Returns: (all_results_sorted, sig_p05_count, sig_fdr05_count)
    """
    all_pvals = array("d")
    results: list[AlignmentResult] = []
    sig_p05_count = 0

    for i, query in enumerate(motifs):
        for j, target in enumerate(motifs):
            if i == j:
                continue

            eff_min_ov = min(min_overlap, query.length, target.length)
            t_norm = target.norm_fwd

            for q_orient in ("FWD", "REV"):
                q_norm = query.norm_fwd if q_orient == "FWD" else query.norm_rev

                min_offset = -(query.length - eff_min_ov)
                max_offset = target.length - eff_min_ov
                num_offsets = max_offset - min_offset + 1

                best_tuple = None

                for offset in range(min_offset, max_offset + 1):
                    q_start = max(0, -offset)
                    q_end = min(query.length, target.length - offset)
                    overlap = q_end - q_start
                    if overlap < eff_min_ov:
                        continue

                    total_score = 0.0
                    for qi in range(q_start, q_end):
                        tj = qi + offset
                        total_score += dot_pcc(q_norm[qi], t_norm[tj])

                    sf = survival_tables[overlap]
                    b_obs = int(round((total_score + overlap) * PCC_SCALE))
                    b_obs = max(0, min(len(sf) - 1, b_obs))
                    p_val = max(sf[b_obs], 1e-300)

                    candidate = (p_val, -total_score, offset, overlap, total_score)
                    if best_tuple is None or candidate < best_tuple:
                        best_tuple = candidate

                if best_tuple is None:
                    continue

                p_val, _, best_offset, overlap, total_score = best_tuple
                all_pvals.append(p_val)
                if p_val <= 0.05:
                    sig_p05_count += 1

                mean_pcc = total_score / overlap
                if p_val < 1e-7:
                    adj_p = min(1.0, p_val * num_offsets)
                else:
                    adj_p = min(1.0, 1.0 - (1.0 - p_val) ** num_offsets)

                results.append(
                    AlignmentResult(
                        query=query,
                        target=target,
                        query_orientation=q_orient,
                        target_orientation="FWD",
                        best_offset=best_offset,
                        overlap_len=overlap,
                        mean_pcc=mean_pcc,
                        total_score=total_score,
                        p_value=p_val,
                        offset_adj_p_value=adj_p,
                        fdr_q_value=1.0,
                    )
                )

    results.sort(key=lambda r: (r.p_value, -r.total_score))

    n_total = len(all_pvals)
    sig_fdr05_count = 0
    if n_total > 0:
        prev_q = 1.0
        for rank in range(n_total, 0, -1):
            res = results[rank - 1]
            bh = min(1.0, res.p_value * n_total / rank)
            if bh < prev_q:
                prev_q = bh
            if prev_q <= 0.05:
                sig_fdr05_count += 1
            res.fdr_q_value = prev_q
    del all_pvals

    return results, sig_p05_count, sig_fdr05_count


def build_run_metadata_rows(
    script_name: str,
    input_path: Path,
    output_dir: Path,
    timestamp_pretty: str,
    motif_count: int,
    total_alignments: int,
    min_overlap: int,
    file_header_lines: list[str],
) -> list[tuple[str, str]]:
    header_note = " | ".join(line.strip() for line in file_header_lines if line.strip())
    return [
        ("Generated By Script", script_name),
        ("Generated Date & Time", timestamp_pretty),
        ("Input Merged TRANSFAC File", str(input_path)),
        ("Output Directory", str(output_dir)),
        ("Total Motifs Parsed & Aligned", str(motif_count)),
        ("Total Alignments Generated", str(total_alignments)),
        ("Filtering Applied", "None (All motifs and all alignments kept)"),
        ("Minimum Overlap (bp)", str(min_overlap)),
        ("Scoring & P-Value Method", "Column-wise Pearson Correlation + 1D DP Empirical Null"),
        ("Input File Header Comments", header_note if header_note else "None"),
    ]


def add_excel_metadata_and_motifs_sheets(
    wb: "openpyxl.Workbook",
    metadata_rows: list[tuple[str, str]],
    motifs: list[Motif],
    write_only: bool = False,
) -> None:
    header_fill = PatternFill("solid", fgColor="1F4E78")
    header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10)
    mono_font = Font(name="Courier New", size=9)

    ws_meta = wb.create_sheet("Run_Metadata")
    ws_meta.column_dimensions["A"].width = 32
    ws_meta.column_dimensions["B"].width = 95
    ws_meta.freeze_panes = "A2"
    ws_meta.append(["Parameter / Field", "Value"])
    for k, v in metadata_rows:
        ws_meta.append([k, v[:32700]])

    if not write_only:
        for cell in ws_meta[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="left", vertical="center")
        for row in ws_meta.iter_rows(min_row=2):
            for cell in row:
                cell.font = body_font
                cell.alignment = Alignment(vertical="top", wrap_text=True)

    ws_mot = wb.create_sheet("All_Input_Motifs")
    mot_headers = [
        "Motif_Index",
        "Display_ID",
        "Accession (AC)",
        "ID",
        "Name_Description",
        "Length_bp",
        "Consensus_FWD",
        "Consensus_REV",
        "Metadata_Summary",
        "Full_Original_TRANSFAC_Block",
    ]
    widths = [12, 20, 16, 18, 30, 11, 20, 20, 40, 55]
    for col_idx, w in enumerate(widths, start=1):
        ws_mot.column_dimensions[get_column_letter(col_idx)].width = w
    ws_mot.freeze_panes = "A2"
    ws_mot.auto_filter.ref = f"A1:{get_column_letter(len(mot_headers))}{max(1, len(motifs) + 1)}"

    ws_mot.append(mot_headers)
    for m in motifs:
        ws_mot.append(
            [
                m.index,
                m.display_id,
                m.accession,
                m.motif_id,
                m.name_desc,
                m.length,
                m.consensus_fwd,
                m.consensus_rev,
                m.metadata_summary[:32700],
                m.raw_block[:32700],
            ]
        )

    if not write_only:
        for cell in ws_mot[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        for row in ws_mot.iter_rows(min_row=2):
            for idx, cell in enumerate(row):
                cell.font = mono_font if idx in (6, 7, 9) else body_font
                cell.alignment = Alignment(vertical="top", wrap_text=True)


def write_summary_files(
    out_dir: Path,
    prefix: str,
    timestamp: str,
    metadata_rows: list[tuple[str, str]],
    motifs: list[Motif],
    alignments: list[AlignmentResult],
) -> list[Path]:
    created: list[Path] = []
    tsv_path = out_dir / f"{prefix}_alignments_summary_{timestamp}.tsv"
    xlsx_path = out_dir / f"{prefix}_alignments_summary_{timestamp}.xlsx"

    headers = [
        "Rank",
        "Query_ID",
        "Query_AC",
        "Query_Name",
        "Query_Len",
        "Query_Orientation",
        "Target_ID",
        "Target_AC",
        "Target_Name",
        "Target_Len",
        "Target_Orientation",
        "Best_Offset",
        "Overlap_Len",
        "Mean_PCC",
        "Total_Score",
        "P_Value",
        "Offset_Adj_P_Value",
        "FDR_Q_Value",
        "Exact_IUPAC_Matches",
        "Query_Aligned",
        "Match_Bar",
        "Target_Aligned",
        "Query_Metadata",
        "Target_Metadata",
    ]

    with open(tsv_path, "w", encoding="utf-8") as f:
        f.write("# ======================================================================\n")
        for k, v in metadata_rows:
            f.write(f"# {k}: {v}\n")
        f.write("# ======================================================================\n")
        f.write("\t".join(headers) + "\n")

        for rank, res in enumerate(alignments, start=1):
            q_line, m_line, t_line, _, exact_matches = get_alignment_visuals(res)
            row = [
                str(rank),
                res.query.display_id,
                res.query.accession,
                res.query.name_desc,
                str(res.query.length),
                res.query_orientation,
                res.target.display_id,
                res.target.accession,
                res.target.name_desc,
                str(res.target.length),
                res.target_orientation,
                str(res.best_offset),
                str(res.overlap_len),
                f"{res.mean_pcc:.4f}",
                f"{res.total_score:.4f}",
                f"{res.p_value:.3e}",
                f"{res.offset_adj_p_value:.3e}",
                f"{res.fdr_q_value:.3e}",
                str(exact_matches),
                q_line,
                m_line,
                t_line,
                res.query.metadata_summary,
                res.target.metadata_summary,
            ]
            f.write("\t".join(row) + "\n")
    created.append(tsv_path)

    if OPENPYXL_AVAILABLE:
        col_widths = [
            8, 18, 14, 24, 10, 12, 18, 14, 24, 10, 12,
            11, 11, 11, 12, 13, 15, 13, 12, 24, 24, 24, 34, 34,
        ]
        use_streaming = len(alignments) > 10_000
        num_chunks = max(1, math.ceil(len(alignments) / EXCEL_ROWS_PER_SHEET))

        if use_streaming:
            wb = openpyxl.Workbook(write_only=True)
            for chunk_idx in range(num_chunks):
                start = chunk_idx * EXCEL_ROWS_PER_SHEET
                end = min(len(alignments), start + EXCEL_ROWS_PER_SHEET)
                sheet_name = (
                    "Alignments_Summary"
                    if num_chunks == 1
                    else f"Alignments_Summary_{chunk_idx + 1}"
                )
                ws = wb.create_sheet(sheet_name)
                for idx, w in enumerate(col_widths, start=1):
                    ws.column_dimensions[get_column_letter(idx)].width = w
                ws.freeze_panes = "A2"
                ws.auto_filter.ref = (
                    f"A1:{get_column_letter(len(headers))}{max(1, (end - start) + 1)}"
                )
                ws.append(headers)
                for rank_offset, res in enumerate(alignments[start:end], start=start + 1):
                    q_line, m_line, t_line, _, exact_matches = get_alignment_visuals(res)
                    ws.append(
                        [
                            rank_offset,
                            res.query.display_id,
                            res.query.accession,
                            res.query.name_desc,
                            res.query.length,
                            res.query_orientation,
                            res.target.display_id,
                            res.target.accession,
                            res.target.name_desc,
                            res.target.length,
                            res.target_orientation,
                            res.best_offset,
                            res.overlap_len,
                            round(res.mean_pcc, 4),
                            round(res.total_score, 4),
                            res.p_value,
                            res.offset_adj_p_value,
                            res.fdr_q_value,
                            exact_matches,
                            q_line,
                            m_line,
                            t_line,
                            res.query.metadata_summary[:32700],
                            res.target.metadata_summary[:32700],
                        ]
                    )
            add_excel_metadata_and_motifs_sheets(wb, metadata_rows, motifs, write_only=True)
            wb.save(xlsx_path)
        else:
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = "Alignments_Summary"

            header_fill = PatternFill("solid", fgColor="1F4E78")
            header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
            body_font = Font(name="Calibri", size=10)
            mono_font = Font(name="Courier New", size=10)
            sig_fill = PatternFill("solid", fgColor="E2EFDA")
            alt_fill = PatternFill("solid", fgColor="F7F9FC")

            ws.append(headers)
            for cell in ws[1]:
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

            for rank, res in enumerate(alignments, start=1):
                q_line, m_line, t_line, _, exact_matches = get_alignment_visuals(res)
                ws.append(
                    [
                        rank,
                        res.query.display_id,
                        res.query.accession,
                        res.query.name_desc,
                        res.query.length,
                        res.query_orientation,
                        res.target.display_id,
                        res.target.accession,
                        res.target.name_desc,
                        res.target.length,
                        res.target_orientation,
                        res.best_offset,
                        res.overlap_len,
                        round(res.mean_pcc, 4),
                        round(res.total_score, 4),
                        res.p_value,
                        res.offset_adj_p_value,
                        res.fdr_q_value,
                        exact_matches,
                        q_line,
                        m_line,
                        t_line,
                        res.query.metadata_summary[:32700],
                        res.target.metadata_summary[:32700],
                    ]
                )

            for r_idx in range(2, len(alignments) + 2):
                p_cell = ws.cell(row=r_idx, column=16)
                is_sig = isinstance(p_cell.value, (int, float)) and p_cell.value <= 0.05
                row_fill = sig_fill if is_sig else (alt_fill if r_idx % 2 == 0 else None)

                for c_idx in range(1, len(headers) + 1):
                    cell = ws.cell(row=r_idx, column=c_idx)
                    cell.font = mono_font if c_idx in (20, 21, 22) else body_font
                    if row_fill is not None:
                        cell.fill = row_fill
                    if c_idx in (14, 15):
                        cell.number_format = "0.0000"
                    elif c_idx in (16, 17, 18):
                        cell.number_format = "0.00E+00"

            for idx, w in enumerate(col_widths, start=1):
                ws.column_dimensions[get_column_letter(idx)].width = w
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = (
                f"A1:{get_column_letter(len(headers))}{max(1, len(alignments) + 1)}"
            )

            add_excel_metadata_and_motifs_sheets(wb, metadata_rows, motifs, write_only=False)
            wb.save(xlsx_path)

        created.append(xlsx_path)

    return created


def write_visual_files(
    out_dir: Path,
    prefix: str,
    timestamp: str,
    metadata_rows: list[tuple[str, str]],
    motifs: list[Motif],
    alignments: list[AlignmentResult],
) -> list[Path]:
    created: list[Path] = []
    txt_path = out_dir / f"{prefix}_alignments_visual_{timestamp}.txt"
    xlsx_path = out_dir / f"{prefix}_alignments_visual_{timestamp}.xlsx"

    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("================================================================================\n")
        f.write("TRANSFAC MOTIF PAIRWISE ALIGNMENTS — VISUAL VALIDATION REPORT\n")
        f.write("================================================================================\n")
        for k, v in metadata_rows:
            f.write(f"{k:<30}: {v}\n")
        f.write("================================================================================\n")
        f.write("Legend: '|' = Strong/Exact Match (PCC >= 0.75) | ':' = Moderate (0.40-0.74)\n")
        f.write("        '.' = Weak (0.10-0.39)                 | ' ' = Mismatch / Overhang\n")
        f.write("================================================================================\n\n")

        for rank, res in enumerate(alignments, start=1):
            _, _, _, v_block, exact_matches = get_alignment_visuals(res)
            f.write(
                f"--- Alignment #{rank} "
                f"------------------------------------------------------------\n"
            )
            f.write(
                f"Query  : {res.query.display_id} ({res.query_orientation}, "
                f"Len={res.query.length} bp, AC={res.query.accession})\n"
            )
            f.write(
                f"Target : {res.target.display_id} ({res.target_orientation}, "
                f"Len={res.target.length} bp, AC={res.target.accession})\n"
            )
            f.write(
                f"Stats  : Offset={res.best_offset:+d} | Overlap={res.overlap_len} bp | "
                f"Exact_IUPAC={exact_matches} | Mean_PCC={res.mean_pcc:.4f} | "
                f"Total_Score={res.total_score:.4f}\n"
            )
            f.write(
                f"Signif : P-value={res.p_value:.3e} | "
                f"Offset_Adj_P={res.offset_adj_p_value:.3e} | "
                f"FDR_Q-value={res.fdr_q_value:.3e}\n"
            )
            f.write("\n")
            f.write(f"  {v_block.replace(chr(10), chr(10) + '  ')}\n\n")
            f.write(f"  Query Info  : {res.query.metadata_summary}\n")
            f.write(f"  Target Info : {res.target.metadata_summary}\n\n")
    created.append(txt_path)

    if OPENPYXL_AVAILABLE:
        vis_headers = [
            "Rank",
            "Query_Motif (Orient)",
            "Target_Motif (Orient)",
            "Overlap_bp",
            "Mean_PCC",
            "P_Value",
            "FDR_Q_Value",
            "Visual_Alignment (Monospace)",
            "Query_Metadata",
            "Target_Metadata",
        ]
        vis_widths = [8, 26, 26, 12, 11, 13, 13, 42, 36, 36]
        use_streaming = len(alignments) > 10_000
        num_chunks = max(1, math.ceil(len(alignments) / EXCEL_ROWS_PER_SHEET))

        if use_streaming:
            wb = openpyxl.Workbook(write_only=True)
            for chunk_idx in range(num_chunks):
                start = chunk_idx * EXCEL_ROWS_PER_SHEET
                end = min(len(alignments), start + EXCEL_ROWS_PER_SHEET)
                sheet_name = (
                    "Visual_Alignments"
                    if num_chunks == 1
                    else f"Visual_Alignments_{chunk_idx + 1}"
                )
                ws = wb.create_sheet(sheet_name)
                for idx, w in enumerate(vis_widths, start=1):
                    ws.column_dimensions[get_column_letter(idx)].width = w
                ws.freeze_panes = "A2"
                ws.auto_filter.ref = (
                    f"A1:{get_column_letter(len(vis_headers))}{max(1, (end - start) + 1)}"
                )
                ws.append(vis_headers)
                for rank_offset, res in enumerate(alignments[start:end], start=start + 1):
                    _, _, _, v_block, _ = get_alignment_visuals(res)
                    ws.append(
                        [
                            rank_offset,
                            f"{res.query.display_id} ({res.query_orientation}, {res.query.length}bp)",
                            f"{res.target.display_id} ({res.target_orientation}, {res.target.length}bp)",
                            res.overlap_len,
                            round(res.mean_pcc, 4),
                            res.p_value,
                            res.fdr_q_value,
                            v_block,
                            res.query.metadata_summary[:32700],
                            res.target.metadata_summary[:32700],
                        ]
                    )
            add_excel_metadata_and_motifs_sheets(wb, metadata_rows, motifs, write_only=True)
            wb.save(xlsx_path)
        else:
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = "Visual_Alignments"

            header_fill = PatternFill("solid", fgColor="1F4E78")
            header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
            body_font = Font(name="Calibri", size=10)
            mono_font = Font(name="Courier New", size=10, bold=True)
            sig_fill = PatternFill("solid", fgColor="E2EFDA")
            thin_border = Border(
                bottom=Side(style="thin", color="D9D9D9"),
                right=Side(style="thin", color="E6E6E6"),
            )

            ws.append(vis_headers)
            for cell in ws[1]:
                cell.fill = header_fill
                cell.font = header_font
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

            for rank, res in enumerate(alignments, start=1):
                _, _, _, v_block, _ = get_alignment_visuals(res)
                ws.append(
                    [
                        rank,
                        f"{res.query.display_id} ({res.query_orientation}, {res.query.length}bp)",
                        f"{res.target.display_id} ({res.target_orientation}, {res.target.length}bp)",
                        res.overlap_len,
                        round(res.mean_pcc, 4),
                        res.p_value,
                        res.fdr_q_value,
                        v_block,
                        res.query.metadata_summary[:32700],
                        res.target.metadata_summary[:32700],
                    ]
                )

            for r_idx in range(2, len(alignments) + 2):
                p_cell = ws.cell(row=r_idx, column=6)
                is_sig = isinstance(p_cell.value, (int, float)) and p_cell.value <= 0.05
                ws.row_dimensions[r_idx].height = 48
                for c_idx in range(1, len(vis_headers) + 1):
                    cell = ws.cell(row=r_idx, column=c_idx)
                    cell.font = mono_font if c_idx == 8 else body_font
                    cell.alignment = Alignment(vertical="center", wrap_text=True)
                    cell.border = thin_border
                    if is_sig:
                        cell.fill = sig_fill
                    if c_idx == 5:
                        cell.number_format = "0.0000"
                    elif c_idx in (6, 7):
                        cell.number_format = "0.00E+00"

            for idx, w in enumerate(vis_widths, start=1):
                ws.column_dimensions[get_column_letter(idx)].width = w
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = (
                f"A1:{get_column_letter(len(vis_headers))}{max(1, len(alignments) + 1)}"
            )

            add_excel_metadata_and_motifs_sheets(wb, metadata_rows, motifs, write_only=False)
            wb.save(xlsx_path)

        created.append(xlsx_path)

    return created


def write_all_input_motifs_files(
    out_dir: Path,
    prefix: str,
    timestamp: str,
    metadata_rows: list[tuple[str, str]],
    file_header_lines: list[str],
    motifs: list[Motif],
) -> list[Path]:
    created: list[Path] = []
    txt_path = out_dir / f"{prefix}_input_motifs_all_{timestamp}.txt"
    xlsx_path = out_dir / f"{prefix}_input_motifs_all_{timestamp}.xlsx"

    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("================================================================================\n")
        f.write("ALL INPUT MERGED TRANSFAC DATA & PARSED CONSENSUS SUMMARY\n")
        f.write("================================================================================\n")
        for k, v in metadata_rows:
            f.write(f"{k:<30}: {v}\n")
        f.write("================================================================================\n\n")

        if file_header_lines:
            f.write("--- ORIGINAL INPUT FILE HEADER LINES ---\n")
            for line in file_header_lines:
                f.write(line + "\n")
            f.write("\n")

        for m in motifs:
            f.write(f"=== Motif #{m.index}: {m.display_id} (Length: {m.length} bp) ===\n")
            f.write(f"Consensus (FWD) : {m.consensus_fwd}\n")
            f.write(f"Consensus (REV) : {m.consensus_rev}\n")
            f.write(f"Metadata Summary: {m.metadata_summary}\n")
            f.write("--- Original TRANSFAC Entry ---\n")
            f.write(m.raw_block + "\n\n")
    created.append(txt_path)

    if OPENPYXL_AVAILABLE:
        wb = openpyxl.Workbook()
        default_ws = wb.active
        add_excel_metadata_and_motifs_sheets(wb, metadata_rows, motifs, write_only=False)
        wb.remove(default_ws)
        wb.save(xlsx_path)
        created.append(xlsx_path)

    return created


# ==============================================================================
# SUMMARY REPORT GENERATOR
# ==============================================================================
def _to_excel_safe(value: Any) -> Any:
    if isinstance(value, (int, float, bool)) or value is None:
        return value
    text = str(value)
    if text.startswith("="):
        text = "'" + text
    return text[:32700]


def _normalize_kv(data: Any, default_label: str = "Path") -> list[tuple[str, Any]]:
    if not data:
        return []
    if isinstance(data, dict):
        return [(str(k), v) for k, v in data.items()]
    if isinstance(data, (list, tuple)):
        return [(f"{default_label} #{i}", v) for i, v in enumerate(data, start=1)]
    return [(default_label, data)]


def generate_summary_report(
    output_dir: str | Path,
    report_title: str = "Script Summary Report",
    prefix: str = "summary_report",
    input_paths: str | Path | list[Any] | dict[str, Any] | None = None,
    parameters: dict[str, Any] | None = None,
    metrics: dict[str, Any] | None = None,
    output_files: list[str | Path] | None = None,
    table_headers: list[str] | None = None,
    table_rows: list[list[Any]] | None = None,
    notes: list[str] | None = None,
    start_time: datetime | None = None,
    status: str = "SUCCESS",
    script_name: str | None = None,
) -> dict[str, Path]:
    out_path = Path(output_dir).expanduser()
    out_path.mkdir(parents=True, exist_ok=True)

    now = datetime.now()
    timestamp_file = now.strftime("%Y-%m-%d_%H-%M-%S")
    timestamp_pretty = now.strftime("%Y-%m-%d %H:%M:%S")

    if script_name is None:
        raw_argv0 = sys.argv[0] if sys.argv and sys.argv[0] else __file__
        detected_script = Path(raw_argv0).name
    else:
        detected_script = script_name

    runtime_str = "Not tracked"
    if isinstance(start_time, datetime):
        elapsed = now - start_time
        total_seconds = elapsed.total_seconds()
        mins, secs = divmod(total_seconds, 60)
        hrs, mins = divmod(int(mins), 60)
        runtime_str = f"{hrs:02d}h {mins:02d}m {secs:05.2f}s"

    input_items = _normalize_kv(input_paths, default_label="Input Pathway")
    param_items = _normalize_kv(parameters, default_label="Parameter")
    metric_items = _normalize_kv(metrics, default_label="Metric")
    output_items = _normalize_kv(output_files, default_label="Output File")

    run_info = [
        ("Report Title", report_title),
        ("Generated By Script", detected_script),
        ("Run Status", status),
        ("Generated Date & Time", timestamp_pretty),
        ("Total Runtime", runtime_str),
        ("Report Output Directory", str(out_path.resolve())),
    ]

    created: dict[str, Path] = {}

    txt_path = out_path / f"{prefix}_{timestamp_file}.txt"
    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("=" * 80 + "\n")
        f.write(f"{report_title.upper()}\n")
        f.write("=" * 80 + "\n\n")

        def write_section(title: str, items: list[tuple[str, Any]]) -> None:
            f.write(f"--- {title} " + "-" * max(5, 75 - len(title)) + "\n")
            if not items:
                f.write("  (None)\n\n")
                return
            max_k = max(len(k) for k, _ in items)
            for k, v in items:
                f.write(f"  {k:<{max_k}} : {v}\n")
            f.write("\n")

        write_section("RUN INFORMATION", run_info)
        write_section("INPUT PATHWAYS", input_items)
        write_section("PARAMETERS", param_items)
        write_section("SUMMARY METRICS", metric_items)
        write_section("GENERATED OUTPUT FILES", output_items)

        if notes:
            f.write("--- NOTES / WARNINGS " + "-" * 59 + "\n")
            for idx, note in enumerate(notes, start=1):
                f.write(f"  {idx}. {note}\n")
            f.write("\n")

        if table_headers and table_rows:
            f.write("--- DETAILED TABLE (ALL MOTIFS) " + "-" * 48 + "\n")
            all_rows = [table_headers] + [[str(c) for c in r] for r in table_rows]
            col_widths = [
                max(len(str(row[c])) if c < len(row) else 0 for row in all_rows)
                for c in range(len(table_headers))
            ]
            header_line = "  " + " | ".join(
                str(table_headers[c]).ljust(col_widths[c]) for c in range(len(table_headers))
            )
            f.write(header_line + "\n")
            f.write("  " + "-+-".join("-" * w for w in col_widths) + "\n")
            for row in table_rows:
                row_line = "  " + " | ".join(
                    (str(row[c]) if c < len(row) else "").ljust(col_widths[c])
                    for c in range(len(table_headers))
                )
                f.write(row_line + "\n")
            f.write("\n")

    created["txt"] = txt_path

    if OPENPYXL_AVAILABLE:
        xlsx_path = out_path / f"{prefix}_{timestamp_file}.xlsx"
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Summary_Report"

        section_fill = PatternFill("solid", fgColor="1F4E78")
        section_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
        key_font = Font(name="Calibri", size=10, bold=True)
        val_font = Font(name="Calibri", size=10)
        alt_fill = PatternFill("solid", fgColor="F5F8FC")

        def add_excel_section(title: str, items: list[tuple[str, Any]]) -> None:
            ws.append([title, ""])
            sec_row = ws.max_row
            for col in (1, 2):
                cell = ws.cell(row=sec_row, column=col)
                cell.fill = section_fill
                cell.font = section_font
                cell.alignment = Alignment(horizontal="left", vertical="center")

            if not items:
                ws.append(["(None)", ""])
            else:
                for idx, (k, v) in enumerate(items):
                    ws.append([_to_excel_safe(k), _to_excel_safe(v)])
                    r = ws.max_row
                    c1 = ws.cell(row=r, column=1)
                    c2 = ws.cell(row=r, column=2)
                    c1.font = key_font
                    c2.font = val_font
                    c1.alignment = Alignment(vertical="top", wrap_text=True)
                    c2.alignment = Alignment(vertical="top", wrap_text=True)
                    if idx % 2 == 1:
                        c1.fill = alt_fill
                        c2.fill = alt_fill
            ws.append(["", ""])

        add_excel_section("RUN INFORMATION", run_info)
        add_excel_section("INPUT PATHWAYS", input_items)
        add_excel_section("PARAMETERS", param_items)
        add_excel_section("SUMMARY METRICS", metric_items)
        add_excel_section("GENERATED OUTPUT FILES", output_items)

        if notes:
            add_excel_section(
                "NOTES / WARNINGS", [(f"Note #{i}", n) for i, n in enumerate(notes, start=1)]
            )

        ws.column_dimensions["A"].width = 32
        ws.column_dimensions["B"].width = 85

        if table_headers and table_rows:
            ws_tbl = wb.create_sheet("All_Motifs_Summary")
            ws_tbl.append([_to_excel_safe(h) for h in table_headers])
            for cell in ws_tbl[1]:
                cell.fill = section_fill
                cell.font = section_font
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

            for r_idx, row in enumerate(table_rows, start=2):
                ws_tbl.append([_to_excel_safe(v) for v in row])
                for c_idx in range(1, len(table_headers) + 1):
                    cell = ws_tbl.cell(row=r_idx, column=c_idx)
                    cell.font = val_font
                    cell.alignment = Alignment(vertical="top", wrap_text=True)
                    if r_idx % 2 == 0:
                        cell.fill = alt_fill

            for c_idx in range(1, len(table_headers) + 1):
                col_vals = [str(table_headers[c_idx - 1])] + [
                    str(r[c_idx - 1]) if c_idx - 1 < len(r) else "" for r in table_rows[:500]
                ]
                width = min(50, max(12, max(len(x) for x in col_vals) + 4))
                ws_tbl.column_dimensions[get_column_letter(c_idx)].width = width

            ws_tbl.freeze_panes = "A2"
            ws_tbl.auto_filter.ref = (
                f"A1:{get_column_letter(len(table_headers))}{len(table_rows) + 1}"
            )

        wb.save(xlsx_path)
        created["xlsx"] = xlsx_path

    return created


def get_user_parameters() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Align all TFBS motifs (FWD and REV) from a merged TRANSFAC file."
    )
    parser.add_argument("-i", "--input", default=None, help="Path to the merged TRANSFAC input file.")
    parser.add_argument("-o", "--output", default=None, help="Path to the output directory.")
    parser.add_argument(
        "-m", "--min-overlap", type=int, default=None, help="Minimum overlap length (default: 4)."
    )
    parser.add_argument(
        "--prefix", default=None, help="Output filename prefix (default: transfac)."
    )
    args = parser.parse_args()

    cli_input_given = args.input is not None
    cli_output_given = args.output is not None

    if not args.input and DIRECT_INPUT_FILE.strip():
        args.input = DIRECT_INPUT_FILE.strip()
    if not args.output and DIRECT_OUTPUT_DIR.strip():
        args.output = DIRECT_OUTPUT_DIR.strip()

    args.min_overlap = (
        args.min_overlap if args.min_overlap is not None else DIRECT_MIN_OVERLAP
    )
    args.prefix = args.prefix if args.prefix is not None else DIRECT_PREFIX

    prompted_for_paths = False
    if not args.input:
        if not sys.stdin.isatty():
            parser.error(
                "--input is required (or set DIRECT_INPUT_FILE inside the script) "
                "when running non-interactively."
            )
        args.input = input("Enter pathway to merged TRANSFAC input file: ").strip()
        prompted_for_paths = True

    if not args.output:
        if not sys.stdin.isatty():
            parser.error(
                "--output is required (or set DIRECT_OUTPUT_DIR inside the script) "
                "when running non-interactively."
            )
        args.output = input("Enter output directory pathway: ").strip()
        prompted_for_paths = True

    if prompted_for_paths and not (cli_input_given or cli_output_given) and sys.stdin.isatty():
        ov_raw = input(
            f"Enter minimum overlap length [Press Enter for default {args.min_overlap}]: "
        ).strip()
        if ov_raw:
            args.min_overlap = max(1, int(ov_raw))
        pf_raw = input(
            f"Enter output filename prefix [Press Enter for '{args.prefix}']: "
        ).strip()
        if pf_raw:
            args.prefix = pf_raw

    return args


def main() -> None:
    run_start_time = datetime.now()
    args = get_user_parameters()
    script_name = Path(__file__).name
    input_path = clean_path(args.input)
    output_dir = clean_path(args.output)

    if not input_path.is_file():
        print(f"Error: Input file not found -> {input_path}")
        sys.exit(1)

    output_dir.mkdir(parents=True, exist_ok=True)
    now = datetime.now()
    timestamp = now.strftime("%Y-%m-%d_%H-%M-%S")
    timestamp_pretty = now.strftime("%Y-%m-%d %H:%M:%S")

    print(f"[{script_name}] Reading merged TRANSFAC file: {input_path}")
    file_header_lines, motifs = parse_transfac_file(input_path)
    print(f"Parsed {len(motifs)} motifs (ALL motifs kept).")

    if len(motifs) < 2:
        print("Error: At least 2 valid TRANSFAC motifs are required for pairwise alignment.")
        sys.exit(1)

    if not OPENPYXL_AVAILABLE:
        print(
            "Warning: 'openpyxl' is not installed. Text/TSV files will be generated, "
            "but .xlsx Excel files will be skipped. Install with: pip install openpyxl"
        )

    max_len = max(m.length for m in motifs)
    print("Building empirical DP null distribution for p-value calculation...")
    survival_tables = build_dp_survival_tables(motifs, max_overlap=max_len)

    print("Aligning ALL motifs (Forward & Reverse-Complement) against ALL other motifs...")
    all_alignments, sig_p05, sig_fdr05 = align_all_motifs(
        motifs, args.min_overlap, survival_tables
    )

    metadata_rows = build_run_metadata_rows(
        script_name=script_name,
        input_path=input_path.resolve(),
        output_dir=output_dir.resolve(),
        timestamp_pretty=timestamp_pretty,
        motif_count=len(motifs),
        total_alignments=len(all_alignments),
        min_overlap=args.min_overlap,
        file_header_lines=file_header_lines,
    )

    created_files: list[Path] = []
    created_files.extend(
        write_summary_files(
            output_dir, args.prefix, timestamp, metadata_rows, motifs, all_alignments
        )
    )
    created_files.extend(
        write_visual_files(
            output_dir, args.prefix, timestamp, metadata_rows, motifs, all_alignments
        )
    )
    created_files.extend(
        write_all_input_motifs_files(
            output_dir, args.prefix, timestamp, metadata_rows, file_header_lines, motifs
        )
    )

    # Build per-motif summary covering ALL motifs (no filtering)
    motif_align_counts: dict[int, int] = {m.index: 0 for m in motifs}
    motif_best_hit: dict[int, AlignmentResult] = {}
    for res in all_alignments:
        q_idx = res.query.index
        motif_align_counts[q_idx] += 1
        if q_idx not in motif_best_hit:
            motif_best_hit[q_idx] = res

    all_motifs_table = []
    for m in motifs:
        best = motif_best_hit.get(m.index)
        all_motifs_table.append(
            [
                m.index,
                m.display_id,
                m.accession,
                m.length,
                motif_align_counts[m.index],
                best.target.display_id if best else "N/A",
                best.query_orientation if best else "N/A",
                round(best.mean_pcc, 4) if best else "N/A",
                f"{best.p_value:.3e}" if best else "N/A",
                f"{best.fdr_q_value:.3e}" if best else "N/A",
            ]
        )

    report_notes = [
        "All motifs and all pairwise alignments (Forward & Reverse-Complement) are "
        "kept with zero filtering applied.",
        "Every motif is listed in All_Motifs_Summary below; complete pairwise alignment "
        "scores and visual alignments are in the alignments_summary and alignments_visual files.",
    ]
    if len(all_alignments) > EXCEL_ROWS_PER_SHEET:
        report_notes.append(
            f"Total alignments ({len(all_alignments):,}) exceeded 1,000,000 rows per Excel tab, "
            "so Excel workbooks were automatically split across numbered tabs to keep every row."
        )
    if not OPENPYXL_AVAILABLE:
        report_notes.append(
            "openpyxl was not installed, so Excel (.xlsx) companion files were skipped."
        )

    summary_report_paths = generate_summary_report(
        output_dir=output_dir,
        report_title="TRANSFAC Motif Alignment Summary Report",
        prefix=f"{args.prefix}_summary_report",
        input_paths={"Merged TRANSFAC Input File": input_path.resolve()},
        parameters={
            "Minimum Overlap (bp)": args.min_overlap,
            "Filtering Applied": "None (All alignments kept)",
            "Output Prefix": args.prefix,
        },
        metrics={
            "Total Motifs Parsed & Aligned": len(motifs),
            "Total Alignments Generated & Written": len(all_alignments),
            "Alignments with P <= 0.05 (Informational)": sig_p05,
            "Alignments with FDR <= 0.05 (Informational)": sig_fdr05,
        },
        output_files=created_files,
        table_headers=[
            "Motif_Idx",
            "Motif_ID",
            "Accession",
            "Len_bp",
            "Alignments_Count",
            "Top_Target_Hit",
            "Top_Orient",
            "Top_Mean_PCC",
            "Top_P_Value",
            "Top_FDR_Q_Value",
        ],
        table_rows=all_motifs_table,
        notes=report_notes,
        start_time=run_start_time,
        script_name=script_name,
    )
    created_files.extend(summary_report_paths.values())

    print("\n=== Alignment Complete ===")
    print(f"Total motifs aligned  : {len(motifs)}")
    print(f"Total alignments saved: {len(all_alignments)} (ALL kept)")
    print("Generated files:")
    for path in created_files:
        print(f"  - {path}")


if __name__ == "__main__":
    main()
