#!/usr/bin/env python3
import os
import pathlib
import glob
import pandas as pd
import argparse
import zipfile, io, re

# Notes
"""
Generates TSVs of tiered fusion candidates filtered by support/readthrough logic,
enriched with STAR-Fusion + AGFusion, then merged with pVACfuse epitopes.
Originally conceptualized by Malachi Griffith, Obi Griffith, and Kelsy Cotto.

Author: Kelsy Cotto (updated with pVACfuse fallback merge)
Date: August 2024 (rev)
"""

# ---- PARSE ARGUMENTS -------------------------------------------------------
HELP_DESCRIPTION = """\
Filter fusion candidates from FusionInspector, annotate them with STAR-Fusion
and AGFusion, and merge them with pVACfuse epitope predictions so they can be
reviewed.

Inputs (read from <working-base>/<final-results>/):
  rnaseq/fusioninspector_evidence/finspector.FusionInspector.fusions.tsv   (required)
  rnaseq/star_fusion/results/star-fusion.fusion_predictions.abridged.coding_effect.tsv  (required)
  rnaseq/star_fusion/results/agfusion_results/ or agfusion_results.zip     (optional)
  pVACfuse/mhc_i/*.all_epitopes.aggregated.tsv                             (optional)
  pVACfuse/mhc_ii/*.all_epitopes.aggregated.tsv                            (optional)

Filtering:
  1. Support: JunctionReadCount > 0 and JunctionReadCount + SpanningFragCount > 5.
  2. Readthrough: keep a fusion if either partner is a fusion gene in the cancer
     gene list (Role in Cancer contains "fusion"), or the partners are on
     different chromosomes, or they are on the same chromosome but on different
     strands or more than 1 Mb apart.

Outputs (written to --output-dir; default <working-base>/<final-results>/fusion_review/):
  tumor-exome.all_epitopes.aggregated.mhc_i.review.tsv   (and .xlsx)
  tumor-exome.all_epitopes.aggregated.mhc_ii.review.tsv  (and .xlsx)
  Each is only written if the matching pVACfuse file exists. The .xlsx copy is
  the same table, with gene symbols, ranges and identifiers written as text so
  Excel does not reinterpret them as dates or numbers.

  agfusion_cds.fa, agfusion_protein.fa, fusion_cds.fa, fusion_protein.fa
  Whole CDS and protein sequences are written here instead of inline, because a
  single sequence can exceed Excel's 32,767 character cell limit and corrupt the
  table on open. Records are named by FusionKey, with an '|isoform<n>' suffix
  where AGFusion reported several isoforms. The review TSVs keep a count column
  (e.g. AGFUS_CDS_SEQUENCE_N) in place of each sequence column.
"""

HELP_EPILOG = """\
example:
  python3 filter_fusions.py --working-base $WORKING_BASE --final-results final_results

The older option names -WB and --fin_results are still accepted.
"""


def parse_arguments(argv=None):
    parser = argparse.ArgumentParser(
        description=HELP_DESCRIPTION,
        epilog=HELP_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-w", "--working-base",
        dest="working_base",
        metavar="DIR",
        help="(required) Case working directory that contains the final results folder "
             "(the $WORKING_BASE used in the README). A trailing slash is optional.",
    )
    parser.add_argument(
        "-f", "--final-results",
        dest="final_results",
        metavar="NAME",
        help="(required) Name of the final results folder inside the working base "
             "(e.g. final_results).",
    )
    parser.add_argument(
        "-o", "--output-dir",
        dest="output_dir",
        metavar="DIR",
        help="Directory to write the review TSVs to; created if it does not exist. "
             "Default: <working-base>/<final-results>/fusion_review/",
    )
    parser.add_argument(
        "-c", "--cancer-genes",
        dest="cancer_genes",
        metavar="TSV",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "CancerGeneCensus-Mar2023.tsv"),
        help="Cancer gene list TSV with 'Gene Symbol' and 'Role in Cancer' columns "
             "(Cancer Gene Census format). Default: CancerGeneCensus-Mar2023.tsv "
             "next to this script.",
    )
    # Older option names, kept for backward compatibility but hidden from --help.
    parser.add_argument("-WB", "--WB", dest="working_base", help=argparse.SUPPRESS)
    parser.add_argument("--fin_results", dest="final_results", help=argparse.SUPPRESS)

    args = parser.parse_args(argv)
    missing = [opt for opt, val in (("--working-base", args.working_base),
                                    ("--final-results", args.final_results)) if not val]
    if missing:
        parser.error("the following arguments are required: " + ", ".join(missing))
    return args

# Read counts pVACfuse repeats in its own columns; dropped so the merge does not show them twice.
PVACFUSE_DROP_COLUMNS = ["JunctionReads", "SpanningFrags",
                         "CounterFusionLeftReads", "CounterFusionRightReads"]

# ---- HELPERS ---------------------------------------------------------------
def _drop_present(df, columns):
    """Drop whichever of `columns` the frame has, returning a new frame.

    Not `inplace=True`: pandas deprecated that keyword in 4.0 (PDEP-8) and warns once per call,
    which on a normal run buried the script's own output in deprecation notices.
    """
    present = [c for c in columns if c in df.columns]
    return df.drop(columns=present) if present else df

def _safe_glob_one(pattern: str):
    """Return a single matching path or raise a helpful error."""
    paths = glob.glob(pattern)
    if not paths:
        raise FileNotFoundError(f"No file matched pattern: {pattern}")
    if len(paths) > 1:
        # If multiple, pick the first but warn (could be refined as needed)
        print(f"[WARN] Multiple files matched pattern; using first:\n  {pattern}\n  -> {paths[0]}")
    return paths[0]

def _parse_fasta_seqs(text: str):
    """Return list of sequences from FASTA text (no Biopython)."""
    if not text:
        return []
    seqs, cur = [], []
    for line in text.splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs

def _first_nonnull(df: pd.DataFrame, cols_regex):
    """Pick first existing column matching any regex; return first non-null value (as str)."""
    for pat in cols_regex:
        for c in df.columns:
            if re.search(pat, c, flags=re.I):
                col = df[c]
                if col.notna().any():
                    return str(col.dropna().iloc[0])
                return None
    return None

def _collect_agfusion_view(ag_dir=None, ag_zip=None):
    """
    Build a table with:
      FusionPartners, AGFUS_LEFT_POS, AGFUS_RIGHT_POS, AGFUS_INFRAME,
      AGFUS_CDS_SEQUENCE, AGFUS_TRANSL
    by scanning either agfusion_results/ (unzipped) or agfusion_results.zip.
    Folder format expected: GENE1-pos1_GENE2-pos2
    """
    rows = []

    def handle_folder(folder_name, file_reader, names_lister, raw_reader=None):
        # Expect: HIC2-21442857_PI4KA-20734553  (we then map to "HIC2_PI4KA")
        m = re.match(r"^([A-Za-z0-9]+)-(-?\d+)_([A-Za-z0-9]+)-(-?\d+)$", folder_name)
        if not m:
            return
        lg, lp, rg, rp = m.groups()
        base = f"{lg}_{rg}"

        # Prefer fusion_transcripts.csv; fallback to any transcript/summary csv
        preferred = f"{folder_name}/{base}.fusion_transcripts.csv"
        target = preferred if preferred in names_lister() else None
        if not target:
            for n in names_lister():
                low = n.lower()
                if n.startswith(folder_name + "/") and low.endswith(".csv") and ("transcript" in low or "summary" in low):
                    target = n
                    break

        ag_inframe = None
        if target:
            try:
                df_csv = file_reader(target)
                ag_inframe = _first_nonnull(df_csv, [r"fusion[_-]?effect", r"\bin[_-]?frame\b", r"\bframe\b", r"\borf"])
            except Exception:
                pass

        cds_member = f"{folder_name}/{base}_cds.fa"
        prot_member = f"{folder_name}/{base}_protein.fa"

        cds_text = raw_reader(cds_member) if raw_reader else None
        prot_text = raw_reader(prot_member) if raw_reader else None

        if ag_dir:
            cds_path  = os.path.join(ag_dir, cds_member)
            prot_path = os.path.join(ag_dir, prot_member)
            if os.path.exists(cds_path):
                cds_text = open(cds_path, "r").read()
            if os.path.exists(prot_path):
                prot_text = open(prot_path, "r").read()

        cds_seqs  = _parse_fasta_seqs(cds_text)
        prot_seqs = _parse_fasta_seqs(prot_text)

        rows.append({
            "FusionPartners": base,
            "AGFUS_LEFT_POS":  int(lp),
            "AGFUS_RIGHT_POS": int(rp),
            "AGFUS_INFRAME": ag_inframe,
            "AGFUS_CDS_SEQUENCE":  ";".join(cds_seqs)  if cds_seqs  else None,
            "AGFUS_TRANSL":        ";".join(prot_seqs) if prot_seqs else None,
        })

    if ag_dir and os.path.isdir(ag_dir):
        def list_names():
            out = []
            for d in os.listdir(ag_dir):
                p = os.path.join(ag_dir, d)
                if os.path.isdir(p):
                    for f in os.listdir(p):
                        out.append(f"{d}/{f}")
            return out

        def file_reader(path_rel):
            return pd.read_csv(os.path.join(ag_dir, path_rel))

        for d in os.listdir(ag_dir):
            if os.path.isdir(os.path.join(ag_dir, d)):
                handle_folder(d, file_reader, list_names, raw_reader=None)

    elif ag_zip and os.path.isfile(ag_zip):
        with zipfile.ZipFile(ag_zip) as zf:
            names = zf.namelist()
            folders = sorted({n.split("/")[0] for n in names if "/" in n})

            def list_names():
                return names

            def file_reader(path_rel):
                with zf.open(path_rel) as fh:
                    return pd.read_csv(io.TextIOWrapper(fh, encoding="utf-8"))

            def raw_reader(member):
                try:
                    with zf.open(member) as fh:
                        return io.TextIOWrapper(fh, encoding="utf-8").read()
                except Exception:
                    return None

            for d in folders:
                handle_folder(d, file_reader, list_names, raw_reader)
    else:
        return None

    return pd.DataFrame(rows).drop_duplicates(subset=["FusionPartners"]) if rows else None

def _build_pvac_maps(pattern):
    """
    Returns two dicts:
      - map_nocat:   'Partners.Transcripts' -> 'frameshift_fusion'|'inframe_fusion'
      - map_partners:'Partners' -> list of (Transcripts, category)

    Parses pVACfuse aggregated 'ID' which looks like:
      <num>.<FusionPartners.Transcripts.Category>.<num>
    """
    files = glob.glob(pattern)
    if not files:
        return {}, {}
    df = pd.read_csv(files[0], sep="\t")
    fk_full = df["ID"].str.replace(
        r"^\d+\.(.*?\.(?:frameshift_fusion|inframe_fusion))\.\d+$", r"\1", regex=True
    )
    fk_nocat = fk_full.str.rsplit(".", n=1).str[0]  # Partners.Transcripts
    fk_cat   = fk_full.str.rsplit(".", n=1).str[1]  # inframe_fusion|frameshift_fusion
    partners = fk_nocat.str.split(".").str[0]       # Partners
    transcripts = fk_nocat.str.split(".").str[1]    # ENSTx_ENSTy

    map_nocat, map_partners = {}, {}
    for p, t, c, k in zip(partners, transcripts, fk_cat, fk_nocat):
        if c not in {"inframe_fusion", "frameshift_fusion"}:
            continue
        map_nocat.setdefault(k, c)
        map_partners.setdefault(p, []).append((t, c))
    return map_nocat, map_partners

def _norm_cds(x):
    """Normalize transcript IDs: convert '.', 'nan', 'None' -> None."""
    x = str(x)
    return None if x in {".", "nan", "None"} else x

# ---- BULK SEQUENCE OFFLOAD -------------------------------------------------
# These columns hold whole CDS / protein sequences. Left inline they dominate the
# review TSV (one AGFusion cell reached 52,817 characters on a real case) and they
# break Excel, which caps a cell at 32,767 characters and wraps the overflow onto
# a following line -- so a 17-line TSV opened as 27 rows. They are written to
# companion FASTA files instead, keyed by FusionKey.
SEQUENCE_COLUMNS = (
    ("AGFUS_CDS_SEQUENCE", "agfusion_cds"),
    ("AGFUS_TRANSL",       "agfusion_protein"),
    ("FUSION_CDS",         "fusion_cds"),
    ("FUSION_TRANSL",      "fusion_protein"),
)
SEQUENCE_SEPARATOR = ";"   # AGFusion isoforms arrive joined by this
COUNT_SUFFIX = "_N"
FASTA_WRAP = 60

def _sequence_list(value):
    """Split one stored cell into its individual sequences, dropping empties."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return []
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "."}:
        return []
    return [s for s in (part.strip() for part in text.split(SEQUENCE_SEPARATOR)) if s]

def _wrap_fasta(seq, width=FASTA_WRAP):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))

def write_sequence_fastas(df, fusion_dir, key_column="FusionKey"):
    """
    Write each bulk sequence column to its own FASTA, one record per isoform.

    The sequences are per-fusion but the review table is per-epitope, so the same
    sequence is repeated on several rows; records are deduplicated on FusionKey.
    Where a cell held several AGFusion isoforms, each becomes its own record named
    '<FusionKey>|isoform<n>'.
    """
    written = []
    if key_column not in df.columns:
        print(f"[WARN] No {key_column} column; skipping FASTA output.")
        return written
    for column, basename in SEQUENCE_COLUMNS:
        if column not in df.columns:
            continue
        path = os.path.join(fusion_dir, f"{basename}.fa")
        seen, records = set(), 0
        with open(path, "w") as out:
            for key, value in zip(df[key_column], df[column]):
                if key in seen:
                    continue
                seen.add(key)
                seqs = _sequence_list(value)
                for n, seq in enumerate(seqs, start=1):
                    name = f"{key}|isoform{n}" if len(seqs) > 1 else str(key)
                    out.write(f">{name}\n{_wrap_fasta(seq)}\n")
                    records += 1
        if records:
            written.append((column, path, records))
            print(f"[OK] Wrote {column} as {records} record(s) for {len(seen)} fusion(s): {path}")
        else:
            os.remove(path)
            print(f"[WARN] No sequences found in {column}; no FASTA written.")
    return written

def replace_sequences_with_counts(df):
    """Swap each bulk sequence column for a count, keeping the original position."""
    out = df.copy()
    for column, _basename in SEQUENCE_COLUMNS:
        if column not in out.columns:
            continue
        counts = out[column].map(lambda v: len(_sequence_list(v)))
        position = out.columns.get_loc(column)
        out = out.drop(columns=[column])
        out.insert(position, column + COUNT_SUFFIX, counts)
    return out

# ---- XLSX CONVENIENCE COPIES -----------------------------------------------
# Excel silently reinterprets some values on import: gene symbols such as SEPT9
# and MARCH1 become dates, and so do ranges such as "1-1234". These columns are
# written as text so they survive. Everything else is written as-is.
XLSX_TEXT_COLUMNS = frozenset({
    "Gene", "#FusionName", "FusionPartners",          # gene symbols
    "CDS_LEFT_RANGE", "CDS_RIGHT_RANGE",              # read as dates
    "FusionKey", "FusionKey_nocat", "TranscriptKey",  # identifiers
    "CDS_LEFT_ID", "CDS_RIGHT_ID",
    "CDS_LEFT_ID_N", "CDS_RIGHT_ID_N",
    "Best Transcript",
})
XLSX_TEXT_PREFIXES = ("LeftGene", "RightGene")        # gene symbols, several suffixes

def _is_text_column(name):
    return name in XLSX_TEXT_COLUMNS or name.startswith(XLSX_TEXT_PREFIXES)

def write_xlsx_copy(df, tsv_path):
    """Write an .xlsx copy of a review table next to its TSV, for opening in Excel."""
    try:
        from openpyxl import Workbook
    except ImportError:
        print("[WARN] openpyxl is not installed; skipping .xlsx copy. "
              "Install it with: pip install -r scripts/requirements.txt")
        return None

    path = os.path.splitext(tsv_path)[0] + ".xlsx"
    wb = Workbook()
    ws = wb.active
    ws.title = "review"

    columns = list(df.columns)
    ws.append(columns)
    text_flags = [_is_text_column(c) for c in columns]

    for record in df.itertuples(index=False, name=None):
        row = []
        for value, as_text in zip(record, text_flags):
            if value is None or (isinstance(value, float) and pd.isna(value)):
                row.append(None)
            elif as_text:
                row.append(str(value))
            else:
                row.append(value)
        ws.append(row)

    for column_index, as_text in enumerate(text_flags, start=1):
        if not as_text:
            continue
        for cell in ws.iter_cols(min_col=column_index, max_col=column_index,
                                 min_row=2, max_row=ws.max_row):
            for c in cell:
                c.number_format = "@"
                # A leading '=', '+' or '@' would otherwise be stored as a formula.
                if isinstance(c.value, str) and c.value[:1] in {"=", "+", "@"}:
                    c.data_type = "s"

    try:
        wb.save(path)
    except OSError as e:
        print(f"[WARN] Could not write {path}: {e}. "
              "If it is open in Excel, close it and run the script again.")
        return None
    print(f"[OK] Wrote Excel copy: {path} (rows: {len(df)}, columns: {len(columns)})")
    return path

# ---- MAIN ------------------------------------------------------------------
def main():
    args = parse_arguments()
    results_dir = os.path.join(args.working_base, args.final_results)

    fusioninspector_path = (
        f"{results_dir}/rnaseq/fusioninspector_evidence/finspector.FusionInspector.fusions.tsv"
    )
    fusion_candidates_df = pd.read_csv(fusioninspector_path, sep="\t")

    fusion_dir = os.path.expanduser(args.output_dir) if args.output_dir else os.path.join(results_dir, "fusion_review")
    pathlib.Path(fusion_dir).mkdir(parents=True, exist_ok=True)

    # --- Support filters
    filt1 = (fusion_candidates_df["JunctionReadCount"] + fusion_candidates_df["SpanningFragCount"]) > 5
    filt2 = (fusion_candidates_df["JunctionReadCount"] > 0)
    fusion_candidates_df_filt = fusion_candidates_df.loc[filt1 & filt2].copy()

    # --- Readthrough logic (KEEP if any of the following holds):
    # (a) gene partner in Cancer Gene Census (Role contains 'fusion'), OR
    # (b) partners on different chromosomes, OR
    # (c) same chromosome AND (different strands OR abs(posL - posR) > 1,000,000)
    # NOTE: The code keeps same-chr/same-strand fusions only if they are FAR apart (>1Mb).
    # (This matches your code; original comment said '< 1,000,000', which would be opposite.)
    cancer_genes = pd.read_csv(os.path.expanduser(args.cancer_genes), sep="\t")
    fusion_genes = cancer_genes[cancer_genes["Role in Cancer"].str.contains("fusion", case=False, na=False)]["Gene Symbol"].tolist()

    # Build boolean condition
    left_chr  = fusion_candidates_df_filt["LeftBreakpoint"].str.split(":").str[0]
    right_chr = fusion_candidates_df_filt["RightBreakpoint"].str.split(":").str[0]
    left_pos  = fusion_candidates_df_filt["LeftBreakpoint"].str.split(":").str[1].astype(int)
    right_pos = fusion_candidates_df_filt["RightBreakpoint"].str.split(":").str[1].astype(int)
    left_str  = fusion_candidates_df_filt["LeftBreakpoint"].str.split(":").str[2]
    right_str = fusion_candidates_df_filt["RightBreakpoint"].str.split(":").str[2]

    partners_a = fusion_candidates_df_filt["#FusionName"].str.split("--").str[0].isin(fusion_genes)
    partners_b = fusion_candidates_df_filt["#FusionName"].str.split("--").str[1].isin(fusion_genes)
    diff_chr   = (left_chr != right_chr)
    same_chr   = ~diff_chr
    diff_str   = (left_str != right_str)
    far_apart  = (left_pos - right_pos).abs() > 1_000_000

    condition = partners_a | partners_b | diff_chr | (same_chr & (diff_str | far_apart))
    filtered_df = fusion_candidates_df_filt.loc[condition].copy()

    # --- Merge STAR-Fusion coding effects
    star_fusion_path = f"{results_dir}/rnaseq/star_fusion/results/star-fusion.fusion_predictions.abridged.coding_effect.tsv"
    star_fusion_df = pd.read_csv(star_fusion_path, sep="\t")

    merged_filtered_df = pd.merge(
        filtered_df,
        star_fusion_df,
        on=["#FusionName", "LeftBreakpoint", "RightBreakpoint"],
        suffixes=('_filtered_fusioninspector', '_starfusion'),
        how="left"
    )

    # Normalize partner label & numeric positions for FI
    merged_filtered_df["FusionPartners"] = merged_filtered_df["#FusionName"].str.replace("--", "_", regex=False)
    merged_filtered_df["FI_LEFT_POS"]  = merged_filtered_df["LeftBreakpoint"].str.split(":").str[1].astype(int)
    merged_filtered_df["FI_RIGHT_POS"] = merged_filtered_df["RightBreakpoint"].str.split(":").str[1].astype(int)

    # --- AGFusion enrichment (optional)
    BP_TOLERANCE = 25
    ag_dir = f"{results_dir}/rnaseq/star_fusion/results/agfusion_results"
    ag_zip = f"{results_dir}/rnaseq/star_fusion/results/agfusion_results.zip"
    agfusion_view = _collect_agfusion_view(ag_dir=ag_dir if os.path.isdir(ag_dir) else None,
                                           ag_zip=ag_zip if os.path.isfile(ag_zip) else None)

    if agfusion_view is not None and len(agfusion_view) > 0:
        merged_filtered_df = merged_filtered_df.merge(agfusion_view, on="FusionPartners", how="left")
        merged_filtered_df["AGFUS_BP_MATCH"] = (
            merged_filtered_df["AGFUS_LEFT_POS"].notna()
            & merged_filtered_df["AGFUS_RIGHT_POS"].notna()
            & ((merged_filtered_df["FI_LEFT_POS"]  - merged_filtered_df["AGFUS_LEFT_POS"]).abs()  <= BP_TOLERANCE)
            & ((merged_filtered_df["FI_RIGHT_POS"] - merged_filtered_df["AGFUS_RIGHT_POS"]).abs() <= BP_TOLERANCE)
        )

    merged_filtered_df = _drop_present(
        merged_filtered_df,
        ["AGFUS_LEFT_CDS", "AGFUS_RIGHT_CDS", "AGFUS_LEFT_TX", "AGFUS_RIGHT_TX"])

    # --- Build FusionCategory (STAR/AGFusion) and TranscriptKey
    star_cat = merged_filtered_df["PROT_FUSION_TYPE"].map({
        "FRAMESHIFT": "frameshift_fusion",
        "INFRAME":    "inframe_fusion"
    })

    def _ag_to_cat(v):
        if v is None:
            return None
        s = str(v).lower()
        if "in-frame" in s or s.strip() == "inframe":
            return "inframe_fusion"
        if "out-of-frame" in s or "frameshift" in s:
            return "frameshift_fusion"
        return None

    ag_cat = merged_filtered_df.get("AGFUS_INFRAME", pd.Series([None]*len(merged_filtered_df))).map(_ag_to_cat)
    merged_filtered_df["FusionCategory"] = star_cat.fillna(ag_cat).fillna("no_cds_prediction")

    # Normalize transcript IDs and construct TranscriptKey
    merged_filtered_df["CDS_LEFT_ID_N"]  = merged_filtered_df["CDS_LEFT_ID"].map(_norm_cds)
    merged_filtered_df["CDS_RIGHT_ID_N"] = merged_filtered_df["CDS_RIGHT_ID"].map(_norm_cds)
    merged_filtered_df["TranscriptKey"] = (
        merged_filtered_df["CDS_LEFT_ID_N"].fillna("NA").astype(str) + "_" +
        merged_filtered_df["CDS_RIGHT_ID_N"].fillna("NA").astype(str)
    )

    # --- pVACfuse-driven upgrade for no_cds_prediction and/or NA transcripts
    map_i_nocat,  map_i_part  = _build_pvac_maps(f"{results_dir}/pVACfuse/mhc_i/*.all_epitopes.aggregated.tsv")
    map_ii_nocat, map_ii_part = _build_pvac_maps(f"{results_dir}/pVACfuse/mhc_ii/*.all_epitopes.aggregated.tsv")

    merged_filtered_df["FusionKey_nocat"] = merged_filtered_df["FusionPartners"] + "." + merged_filtered_df["TranscriptKey"]

    def _upgrade_cat_and_transcripts(row):
        # If we already have a good category and non-NA transcripts, keep them
        if row["FusionCategory"] != "no_cds_prediction" and "NA" not in row["TranscriptKey"]:
            return pd.Series([row["FusionCategory"], row["TranscriptKey"]])

        partners = row["FusionPartners"]
        nocat    = row["FusionKey_nocat"]

        # 1) Exact Partners.Transcripts match: use its category
        cat = map_i_nocat.get(nocat) or map_ii_nocat.get(nocat)
        if cat in {"inframe_fusion","frameshift_fusion"}:
            return pd.Series([cat, row["TranscriptKey"]])

        # 2) Fallback: partners-only — adopt first pVACfuse transcript pair & category
        cand_list = (map_i_part.get(partners) or []) + (map_ii_part.get(partners) or [])
        if cand_list:
            t, c = cand_list[0]  # pick the first; refine if needed
            return pd.Series([c, t])

        # 3) No upgrade available
        return pd.Series([row["FusionCategory"], row["TranscriptKey"]])

    merged_filtered_df[["FusionCategory","TranscriptKey"]] = (
        merged_filtered_df.apply(_upgrade_cat_and_transcripts, axis=1)
    )

    # Final FusionKey
    merged_filtered_df["FusionKey"] = (
        merged_filtered_df["FusionPartners"] + "." +
        merged_filtered_df["TranscriptKey"] + "." +
        merged_filtered_df["FusionCategory"]
    )

    # --- Merge with pVACfuse aggregated outputs (MHC I & II)
    # Keep the merged frames so the companion FASTAs cover exactly the fusions
    # that reach a review TSV, not every fusion that survived the filters.
    review_frames = []
    try:
        pvacfuse_file_mhc_i = _safe_glob_one(f"{results_dir}/pVACfuse/mhc_i/*.all_epitopes.aggregated.tsv")
        pvacfuse_df_mhc_i = pd.read_csv(pvacfuse_file_mhc_i, sep="\t")
        pvacfuse_df_mhc_i["FusionKey"] = pvacfuse_df_mhc_i["ID"].str.replace(
            r"^\d+\.(.*?\.(?:frameshift_fusion|inframe_fusion))\.\d+$", r"\1", regex=True
        )
        merged_class_i_df = pd.merge(
            pvacfuse_df_mhc_i,
            merged_filtered_df,
            on="FusionKey",
            how="inner"
        )
        merged_class_i_df = _drop_present(merged_class_i_df, PVACFUSE_DROP_COLUMNS)
        review_frames.append(merged_class_i_df)
        review_class_i_df = replace_sequences_with_counts(merged_class_i_df)
        review_class_i_path = f"{fusion_dir}/tumor-exome.all_epitopes.aggregated.mhc_i.review.tsv"
        review_class_i_df.to_csv(
            review_class_i_path,
            sep="\t",
            index=False
        )
        print(f"[OK] Wrote MHC I review: {review_class_i_path}  "
              f"(rows: {len(merged_class_i_df)})")
        write_xlsx_copy(review_class_i_df, review_class_i_path)
    except FileNotFoundError as e:
        print(f"[WARN] Skipping MHC I merge: {e}")

    try:
        pvacfuse_file_mhc_ii = _safe_glob_one(f"{results_dir}/pVACfuse/mhc_ii/*.all_epitopes.aggregated.tsv")
        pvacfuse_df_mhc_ii = pd.read_csv(pvacfuse_file_mhc_ii, sep="\t")
        pvacfuse_df_mhc_ii["FusionKey"] = pvacfuse_df_mhc_ii["ID"].str.replace(
            r"^\d+\.(.*?\.(?:frameshift_fusion|inframe_fusion))\.\d+$", r"\1", regex=True
        )
        merged_class_ii_df = pd.merge(
            pvacfuse_df_mhc_ii,
            merged_filtered_df,
            on="FusionKey",
            how="inner"
        )
        merged_class_ii_df = _drop_present(merged_class_ii_df, PVACFUSE_DROP_COLUMNS)
        review_frames.append(merged_class_ii_df)
        review_class_ii_df = replace_sequences_with_counts(merged_class_ii_df)
        review_class_ii_path = f"{fusion_dir}/tumor-exome.all_epitopes.aggregated.mhc_ii.review.tsv"
        review_class_ii_df.to_csv(
            review_class_ii_path,
            sep="\t",
            index=False
        )
        print(f"[OK] Wrote MHC II review: {review_class_ii_path} "
              f"(rows: {len(merged_class_ii_df)})")
        write_xlsx_copy(review_class_ii_df, review_class_ii_path)
    except FileNotFoundError as e:
        print(f"[WARN] Skipping MHC II merge: {e}")

    # --- Companion FASTAs for the bulk sequence columns
    if review_frames:
        write_sequence_fastas(pd.concat(review_frames, ignore_index=True), fusion_dir)

    # Small summary
    print(f"[Summary] FusionInspector input: {len(fusion_candidates_df)}")
    print(f"[Summary] After support filters: {len(fusion_candidates_df_filt)}")
    print(f"[Summary] After readthrough filters: {len(filtered_df)}")
    print(f"[Summary] Unique fusions after STAR/AGFusion merge: {merged_filtered_df['#FusionName'].nunique()}")

if __name__ == "__main__":
    main()
