"""Sample sheet parser, bcl-convert v2 converter, OverrideCycles generator, and static pre-flight validator."""

from __future__ import annotations

import csv
import io
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from bclconvert.bcl_meta import BclRunMetadata, ReadSpec

_DNA_RE = re.compile(r"^[ACGT]+$")
_VALID_SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9_-]{1,100}$")
_COMP_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

ASSAY_TO_PIPELINE: dict[str, str] = {
    "labelseq_abundance": "labelseq",
    "labelseq_activity": "labelseq",
    "labelseq_interaction": "labelseq",
    "sortseq": "sortseq",
    "growth": "growth",
    "barcode_qc": "barcode_qc",
}
VALID_ASSAYS: tuple[str, ...] = tuple(ASSAY_TO_PIPELINE.keys())


def infer_pipeline_from_assay(assay: str) -> str:
    """Infer canonical seqtoscore pipeline name from an Assay value."""
    norm = (assay or "").strip().lower()
    if not norm:
        return ""
    if norm in ASSAY_TO_PIPELINE:
        return ASSAY_TO_PIPELINE[norm]
    if norm.startswith("labelseq"):
        return "labelseq"
    if norm.startswith("sortseq"):
        return "sortseq"
    if norm.startswith("growth"):
        return "growth"
    if norm.startswith("barcode_qc") or norm.startswith("barcodeqc"):
        return "barcode_qc"
    return ""


def _parse_kv_notes(notes_str: str) -> tuple[dict[str, str], list[str]]:
    """Parse semicolon-delimited 'key=value' pairs plus any bare freeform tokens."""
    kv: dict[str, str] = {}
    bare: list[str] = []
    for raw_tok in (notes_str or "").split(";"):
        tok = _clean_custom_value(raw_tok)
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
            k_clean = k.strip().lower()
            v_clean = v.strip()
            if k_clean and v_clean:
                kv[k_clean] = v_clean
            elif tok:
                bare.append(tok)
        else:
            bare.append(tok)
    return kv, bare


def compose_pipeline_notes(
    *,
    assay: str = "",
    pipeline: str = "",
    library: str = "",
    sample_project: str = "",
    condition: str = "",
    channel_bin: str = "",
    channel: str = "",
    bin_val: str = "",
    timepoint: str = "",
    rep: str = "",
    extra_notes: str = "",
    legacy_pipeline_notes: str = "",
) -> str:
    """Compose canonical semicolon-separated pipeline_notes from structured columns + optional notes.

    - If only legacy_pipeline_notes is provided (no structured columns filled), returns it cleaned verbatim.
    - If any structured column is populated, infers `pipeline` from `assay` when omitted, falls back
      `library` to `sample_project` when omitted, maps `channel_bin` to `bin=` for sortseq or `channel=`
      for labelseq/growth, and merges any `extra_notes` (and `legacy_pipeline_notes`) without duplicate keys.
    """
    assay_c = _clean_custom_value(assay)
    pipeline_c = _clean_custom_value(pipeline)
    library_c = _clean_custom_value(library)
    project_c = _clean_custom_value(sample_project)
    condition_c = _clean_custom_value(condition)
    channel_bin_c = _clean_custom_value(channel_bin)
    channel_c = _clean_custom_value(channel)
    bin_c = _clean_custom_value(bin_val)
    timepoint_c = _clean_custom_value(timepoint)
    rep_c = _clean_custom_value(rep)
    extra_c = _clean_custom_value(extra_notes)
    legacy_c = _clean_custom_value(legacy_pipeline_notes)

    has_structured = any(
        [assay_c, pipeline_c, library_c, condition_c, channel_bin_c, channel_c, bin_c, timepoint_c, rep_c]
    )
    if not has_structured:
        if legacy_c and extra_c:
            # Merge both cleanly without duplicate keys
            l_kv, l_bare = _parse_kv_notes(legacy_c)
            e_kv, e_bare = _parse_kv_notes(extra_c)
            merged = {**l_kv, **e_kv}
            parts = [f"{k}={v}" for k, v in merged.items()]
            for tok in l_bare + e_bare:
                if tok not in parts:
                    parts.append(tok)
            return "; ".join(parts)
        return legacy_c or extra_c

    # Start with legacy_pipeline_notes (lowest priority, e.g. round-tripping SampleSheet.csv)
    legacy_kv, legacy_bare = _parse_kv_notes(legacy_c)
    extra_kv, extra_bare = _parse_kv_notes(extra_c)

    eff_assay = assay_c or legacy_kv.get("assay", "")
    eff_pipeline = (
        extra_kv.get("pipeline")
        or pipeline_c
        or infer_pipeline_from_assay(eff_assay)
        or legacy_kv.get("pipeline", "")
    )
    eff_library = library_c or extra_kv.get("library") or legacy_kv.get("library") or project_c
    eff_condition = condition_c or extra_kv.get("condition") or legacy_kv.get("condition", "")
    eff_rep = rep_c or extra_kv.get("rep") or legacy_kv.get("rep", "")

    ordered: dict[str, str] = {}
    if eff_pipeline:
        ordered["pipeline"] = eff_pipeline
    if eff_library:
        ordered["library"] = eff_library
    if eff_assay:
        ordered["assay"] = eff_assay
    if eff_condition:
        ordered["condition"] = eff_condition

    if channel_bin_c:
        is_sortseq = eff_pipeline.lower() == "sortseq" or eff_assay.lower() == "sortseq"
        ordered["bin" if is_sortseq else "channel"] = channel_bin_c
    if channel_c and "channel" not in ordered:
        ordered["channel"] = channel_c
    if bin_c and "bin" not in ordered:
        ordered["bin"] = bin_c
    if timepoint_c and "timepoint" not in ordered:
        ordered["timepoint"] = timepoint_c

    if eff_rep:
        ordered["rep"] = eff_rep

    # Merge any remaining keys from legacy_kv then extra_kv (extra_notes can override or extend)
    for k, v in legacy_kv.items():
        if k not in ordered:
            ordered[k] = v
    for k, v in extra_kv.items():
        ordered[k] = v

    parts = [f"{k}={v}" for k, v in ordered.items()]
    for tok in legacy_bare + extra_bare:
        if tok not in parts:
            parts.append(tok)
    return "; ".join(parts)


def reverse_complement(seq: str) -> str:
    """Return reverse complement of a DNA index string."""
    return seq.strip().translate(_COMP_TABLE)[::-1].upper()


def sanitize_sample_id(raw: str) -> str:
    """Sanitize a lab Sample_ID strictly into bcl-convert v2 legal [A-Za-z0-9_-] (<=100 chars)."""
    s = raw.strip()
    s = re.sub(r"[^A-Za-z0-9_-]+", "_", s)
    s = re.sub(r"_+", "_", s).strip("_")
    if not s:
        s = "Sample"
    return s[:100]


def _clean_custom_value(val: str) -> str:
    """Keep custom_* CSV values single-line and free of quotes/commas for strict bcl-convert parsing."""
    s = re.sub(r"[\r\n\t]+", " ", (val or "").strip())
    s = s.replace('"', "")
    s = re.sub(r"\s*,\s*", " ", s)
    return re.sub(r" {2,}", " ", s).strip()


def _parse_float(val: str) -> float | None:
    s = (val or "").strip().rstrip("%").replace(",", "")
    if not s or s.startswith("#"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


@dataclass
class SampleSheetRow:
    """Normalized sample row ready for bcl-convert v2 output."""

    sample_id: str
    raw_sample_id: str
    index: str
    index2: str = ""
    lane: str = ""
    override_cycles: str = ""
    sample_project: str = ""
    pipeline_notes: str = ""
    assay: str = ""
    library: str = ""
    condition: str = ""
    channel_bin: str = ""
    rep: str = ""
    extra_notes: str = ""
    requested_reads_m: float | None = None
    pool_pct: float | None = None
    i7_index_id: str = ""
    i5_index_id: str = ""
    index_primer_set: str = ""
    read_primer_id: str = ""
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class ParsedPoolingSheet:
    """Parsed representation of a Fowler Lab Google Sheet, bcl2fastq v1, or bcl-convert v2 sheet."""

    source_path: str
    source_format: str  # "pooling_sheet" | "bcl2fastq_v1" | "bclconvert_v2"
    samples: list[SampleSheetRow] = field(default_factory=list)
    expected_phix_pct: float | None = None
    phix_requested_reads_m: float | None = None
    claimed_reads_m: float | None = None
    available_reads_m: float | None = None
    sheet_run_date: str = ""
    renames: list[dict[str, str]] = field(default_factory=list)
    skipped_rows: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


@dataclass
class ValidationReport:
    """Static pre-flight validation summary for a bcl-convert v2 SampleSheet."""

    ok: bool
    n_samples: int
    n_with_pipeline_notes: int
    n_renamed: int
    mixed_index_lengths: bool
    global_override_cycles: str | None
    uses_per_sample_override_cycles: bool
    barcode_mismatches_i1: int
    barcode_mismatches_i2: int
    min_hamming_distance: int | None
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    renames: list[dict[str, str]] = field(default_factory=list)
    index_length_summary: dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _find_col(header_norm: list[str], candidates: list[str], *, skip_indices: set[int] | None = None) -> int | None:
    skip = skip_indices or set()
    for cand in candidates:
        for i, h in enumerate(header_norm):
            if i in skip:
                continue
            if h == cand:
                return i
    return None


def _extract_top_pooling_meta(rows: list[list[str]], header_idx: int) -> dict[str, Any]:
    """Scan pooling-calculator rows above the sample header for RUN DATE, AVAILABLE/CLAIMED READS, etc."""
    meta: dict[str, Any] = {}
    for row in rows[:header_idx]:
        for idx, cell in enumerate(row):
            low = re.sub(r"\s+", " ", cell.strip().lower())
            if not low:
                continue
            # Grab next non-empty cell to the right
            nxt = ""
            for j in range(idx + 1, min(len(row), idx + 4)):
                if row[j].strip():
                    nxt = row[j].strip()
                    break
            if not nxt:
                continue
            if low in ("run date", "run_date"):
                meta["sheet_run_date"] = nxt
            elif "available reads" in low:
                meta["available_reads_m"] = _parse_float(nxt)
            elif "claimed reads" in low:
                meta["claimed_reads_m"] = _parse_float(nxt)
            elif "expected phix" in low or low == "expected_phix_pct":
                meta["expected_phix_pct"] = _parse_float(nxt)
    return meta


def parse_sample_sheet(
    sheet_path: Path,
    *,
    revcomp_index2: bool = False,
    revcomp_index1: bool = False,
    revcomp_i5_projects: set[str] | None = None,
) -> ParsedPoolingSheet:
    """Parse a messy Fowler Lab Google Sheet export, bcl2fastq v1 sheet, or bcl-convert v2 sheet."""
    p = Path(sheet_path)
    if not p.is_file():
        raise FileNotFoundError(f"Sample sheet not found: {p}")

    delim = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
    raw_rows: list[list[str]] = []
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.reader(fh, delimiter=delim):
            raw_rows.append(row)

    # Detect format & locate the sample table header row
    source_format = "pooling_sheet"
    data_section_start = 0
    for i, row in enumerate(raw_rows):
        first = row[0].strip().lower() if row else ""
        if first == "[bclconvert_data]":
            source_format = "bclconvert_v2"
            data_section_start = i + 1
            break
        if first == "[data]":
            source_format = "bcl2fastq_v1"
            data_section_start = i + 1
            break

    header_idx: int | None = None
    for i in range(data_section_start, len(raw_rows)):
        norm = [re.sub(r"\s+", " ", c.strip().lower()) for c in raw_rows[i]]
        if "sample_id" in norm or "sample_name" in norm:
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(f"Could not find 'Sample_ID' or 'Sample_Name' header row in {p}")

    top_meta = _extract_top_pooling_meta(raw_rows, header_idx) if source_format == "pooling_sheet" else {}

    header_raw = raw_rows[header_idx]
    header_norm = [re.sub(r"\s+", " ", c.strip().lower()) for c in header_raw]

    id_col = _find_col(header_norm, ["sample_id", "sample_name"])
    assert id_col is not None
    i7_col = _find_col(header_norm, ["index", "index1", "i7_index", "index_1"])
    i5_col = _find_col(header_norm, ["index2", "i5_index", "index_2"])
    corr_i5_col = _find_col(header_norm, ["corrected index2", "corrected_index2"])
    lane_col = _find_col(header_norm, ["lane"])
    proj_col = _find_col(header_norm, ["sample_project", "custom_sample_project", "project", "owner"])
    notes_col = _find_col(header_norm, ["pipeline_notes", "custom_pipeline_notes"])
    assay_col = _find_col(header_norm, ["assay", "custom_assay"])
    pipeline_col = _find_col(header_norm, ["pipeline", "custom_pipeline"])
    library_col = _find_col(header_norm, ["library", "custom_library"])
    condition_col = _find_col(header_norm, ["condition", "custom_condition"])
    channel_bin_col = _find_col(
        header_norm, ["channel_bin", "channel_or_bin", "channel/bin", "custom_channel_bin"]
    )
    channel_col = _find_col(header_norm, ["channel", "custom_channel"])
    bin_col = _find_col(header_norm, ["bin", "custom_bin"])
    timepoint_col = _find_col(header_norm, ["timepoint", "custom_timepoint"])
    rep_col = _find_col(header_norm, ["rep", "replicate", "custom_rep"])
    extra_notes_col = _find_col(header_norm, ["extra_notes", "custom_extra_notes"])
    req_col = _find_col(
        header_norm,
        [
            "requested_reads_m",
            "custom_requested_reads_m",
            "requested reads (m)",
            "requested reads",
        ],
    )
    pct_col = _find_col(header_norm, ["pool_pct", "% of pool", "percent of pool"])
    i7_id_col = _find_col(header_norm, ["i7_index_id", "i7_id"])
    i5_id_col = _find_col(header_norm, ["i5_index_id", "i5_id"])
    primer_set_col = _find_col(header_norm, ["index_primer_set", "index_id"])
    read_primer_col = _find_col(header_norm, ["read_primer_id", "read_id"])
    wet_notes_col = _find_col(header_norm, ["notes", "wet_lab_notes", "description"])
    override_col = _find_col(header_norm, ["overridecycles", "override_cycles"])

    if i7_col is None:
        raise ValueError(
            f"Could not find an i7 index column ('Index' or 'index1') in header of {p}: {header_raw}"
        )

    samples: list[SampleSheetRow] = []
    renames: list[dict[str, str]] = []
    skipped_rows: list[str] = []
    warnings: list[str] = []
    seen_sanitized: dict[str, int] = {}

    expected_phix_pct: float | None = top_meta.get("expected_phix_pct")
    phix_req_m: float | None = None
    flip_projects_norm = {x.strip().lower() for x in (revcomp_i5_projects or set()) if x.strip()}

    def _cell(r: list[str], col: int | None) -> str:
        if col is None or col >= len(r):
            return ""
        return r[col].strip()

    for row_num, row in enumerate(raw_rows[header_idx + 1 :], start=header_idx + 2):
        # Stop if a new [Section] starts in v1/v2 sheets
        if row and row[0].strip().startswith("[") and row[0].strip().endswith("]"):
            break

        raw_id = _cell(row, id_col)
        idx1 = re.sub(r"\s+", "", _cell(row, i7_col)).upper()
        idx2_raw = re.sub(r"\s+", "", _cell(row, i5_col)).upper()
        corr_idx2 = re.sub(r"\s+", "", _cell(row, corr_i5_col)).upper()

        # Skip blank spacer rows or floating formula/unused-primer rows without a Sample_ID
        if not raw_id:
            if idx1 or idx2_raw:
                skipped_rows.append(f"Row {row_num}: index without Sample_ID ({idx1}/{idx2_raw})")
            continue

        # Handle PhiX spike-in rows cleanly: record expected_phix_pct, exclude from [BCLConvert_Data]
        if raw_id.lower().startswith("phix"):
            pct = _parse_float(_cell(row, pct_col))
            req = _parse_float(_cell(row, req_col))
            if pct is not None:
                expected_phix_pct = pct
            if req is not None:
                phix_req_m = req
            skipped_rows.append(f"Row {row_num}: PhiX row '{raw_id}' excluded from demux data (recorded for QC)")
            continue

        # Skip rows that have a Sample_ID label but zero index sequence (e.g. section headers/notes)
        if not idx1 and not idx2_raw:
            skipped_rows.append(f"Row {row_num}: '{raw_id}' has no index sequence")
            continue

        idx2 = idx2_raw
        if corr_idx2:
            warnings.append(
                f"Row {row_num} ({raw_id}): used 'Corrected index2' ({corr_idx2}) instead of 'index2' ({idx2_raw})."
            )
            idx2 = corr_idx2

        proj = _cell(row, proj_col)
        primer_set = _cell(row, primer_set_col)

        if revcomp_index1 and idx1:
            idx1 = reverse_complement(idx1)
        do_rc_i2 = revcomp_index2 or (
            bool(flip_projects_norm)
            and (proj.lower() in flip_projects_norm or primer_set.lower() in flip_projects_norm)
        )
        if do_rc_i2 and idx2:
            idx2 = reverse_complement(idx2)

        clean_id = sanitize_sample_id(raw_id)
        if clean_id in seen_sanitized:
            seen_sanitized[clean_id] += 1
            dedup_id = f"{clean_id}_{seen_sanitized[clean_id]}"
            warnings.append(
                f"Row {row_num}: duplicate sanitized Sample_ID '{clean_id}' (raw '{raw_id}') disambiguated to '{dedup_id}'."
            )
            clean_id = dedup_id
        else:
            seen_sanitized[clean_id] = 1

        if clean_id != raw_id:
            renames.append({"row": str(row_num), "raw_sample_id": raw_id, "sample_id": clean_id})

        assay_val = _cell(row, assay_col)
        pipeline_val = _cell(row, pipeline_col)
        library_val = _cell(row, library_col)
        condition_val = _cell(row, condition_col)
        channel_bin_val = _cell(row, channel_bin_col)
        channel_val = _cell(row, channel_col)
        bin_val = _cell(row, bin_col)
        timepoint_val = _cell(row, timepoint_col)
        rep_val = _cell(row, rep_col)
        extra_notes_val = _cell(row, extra_notes_col)
        legacy_notes_val = _cell(row, notes_col)

        eff_channel_bin = channel_bin_val or channel_val or bin_val or timepoint_val
        eff_library = library_val or (
            proj
            if any([assay_val, pipeline_val, condition_val, eff_channel_bin, rep_val])
            else ""
        )
        composed_notes = compose_pipeline_notes(
            assay=assay_val,
            pipeline=pipeline_val,
            library=library_val,
            sample_project=proj,
            condition=condition_val,
            channel_bin=channel_bin_val,
            channel=channel_val,
            bin_val=bin_val,
            timepoint=timepoint_val,
            rep=rep_val,
            extra_notes=extra_notes_val,
            legacy_pipeline_notes=legacy_notes_val,
        )

        samples.append(
            SampleSheetRow(
                sample_id=clean_id,
                raw_sample_id=raw_id,
                index=idx1,
                index2=idx2,
                lane=_cell(row, lane_col),
                override_cycles=_cell(row, override_col),
                sample_project=proj,
                pipeline_notes=composed_notes,
                assay=assay_val,
                library=eff_library,
                condition=condition_val,
                channel_bin=eff_channel_bin,
                rep=rep_val,
                extra_notes=extra_notes_val,
                requested_reads_m=_parse_float(_cell(row, req_col)),
                pool_pct=_parse_float(_cell(row, pct_col)),
                i7_index_id=_cell(row, i7_id_col),
                i5_index_id=_cell(row, i5_id_col),
                index_primer_set=primer_set,
                read_primer_id=_cell(row, read_primer_col),
                notes=_cell(row, wet_notes_col),
            )
        )

    return ParsedPoolingSheet(
        source_path=str(p),
        source_format=source_format,
        samples=samples,
        expected_phix_pct=expected_phix_pct,
        phix_requested_reads_m=phix_req_m,
        claimed_reads_m=top_meta.get("claimed_reads_m"),
        available_reads_m=top_meta.get("available_reads_m"),
        sheet_run_date=top_meta.get("sheet_run_date", ""),
        renames=renames,
        skipped_rows=skipped_rows,
        warnings=warnings,
    )


def build_override_cycles_for_row(reads: list[ReadSpec], i7_len: int, i5_len: int) -> str:
    """Compute positional bcl-convert OverrideCycles string matching RunInfo.xml Read order."""
    tokens: list[str] = []
    idx_seen = 0
    for r in reads:
        if not r.is_indexed:
            tokens.append(f"Y{r.num_cycles}")
            continue
        idx_seen += 1
        target_len = i7_len if idx_seen == 1 else i5_len
        if target_len == 0:
            tokens.append(f"N{r.num_cycles}")
        elif target_len == r.num_cycles:
            tokens.append(f"I{r.num_cycles}")
        elif target_len < r.num_cycles:
            tokens.append(f"I{target_len}N{r.num_cycles - target_len}")
        else:
            raise ValueError(
                f"Index {idx_seen} length ({target_len} bp) exceeds physical RunInfo.xml cycles ({r.num_cycles} bp)."
            )
    return ";".join(tokens)


def _hamming(a: str, b: str) -> int:
    n = min(len(a), len(b))
    return sum(c1 != c2 for c1, c2 in zip(a[:n], b[:n]))


def validate_and_prepare_sheet(
    parsed: ParsedPoolingSheet,
    *,
    bcl_meta: BclRunMetadata | None = None,
    mismatches_i1: int = 1,
    mismatches_i2: int = 1,
    auto_adjust_mismatches: bool = False,
) -> ValidationReport:
    """Validate samples, compute OverrideCycles (global or per-sample), check collisions & dark cycles."""
    errors: list[str] = []
    warnings: list[str] = list(parsed.warnings)

    samples = parsed.samples
    if not samples:
        errors.append("No valid sample rows found in sample sheet.")

    # 1. Sample_ID & DNA validation
    seen_ids: set[str] = set()
    len_counts: dict[str, int] = {}
    for s in samples:
        if not _VALID_SAMPLE_ID_RE.match(s.sample_id):
            errors.append(f"Illegal Sample_ID '{s.sample_id}' (must match [A-Za-z0-9_-], <=100 chars).")
        if s.sample_id in seen_ids:
            errors.append(f"Duplicate Sample_ID '{s.sample_id}'.")
        seen_ids.add(s.sample_id)

        if not s.index or not _DNA_RE.match(s.index):
            errors.append(f"Sample '{s.sample_id}': invalid Index '{s.index}' (must be uppercase ACGT).")
        if s.index2 and not _DNA_RE.match(s.index2):
            errors.append(f"Sample '{s.sample_id}': invalid Index2 '{s.index2}' (must be uppercase ACGT or blank).")

        key = f"i7={len(s.index)},i5={len(s.index2)}"
        len_counts[key] = len_counts.get(key, 0) + 1

    mixed_lengths = len(len_counts) > 1
    global_override: str | None = None
    uses_per_sample_override = False

    # 2. OverrideCycles calculation against RunInfo.xml
    if bcl_meta is not None and bcl_meta.reads:
        per_row_overrides: list[str] = []
        for s in samples:
            try:
                ov = s.override_cycles or build_override_cycles_for_row(
                    bcl_meta.reads, len(s.index), len(s.index2)
                )
            except ValueError as exc:
                errors.append(f"Sample '{s.sample_id}': {exc}")
                ov = ""
            per_row_overrides.append(ov)

        unique_ovs = {ov for ov in per_row_overrides if ov}
        if len(unique_ovs) > 1:
            uses_per_sample_override = True
            for s, ov in zip(samples, per_row_overrides):
                s.override_cycles = ov
            warnings.append(
                f"Mixed index lengths detected ({len_counts}); emitting per-sample OverrideCycles in [BCLConvert_Data] (requires bcl-convert >= 4.1)."
            )
        elif len(unique_ovs) == 1:
            only_ov = next(iter(unique_ovs))
            # Only emit global OverrideCycles if masking/N cycles are needed
            if "N" in only_ov:
                global_override = only_ov
            for s in samples:
                s.override_cycles = ""
    elif mixed_lengths:
        warnings.append(
            f"Mixed index lengths detected ({len_counts}), but no --bcl-dir RunInfo.xml was provided to auto-generate per-sample OverrideCycles."
        )

    # 3. Duplicate & pairwise Hamming collision check (grouped by Lane)
    by_lane: dict[str, list[SampleSheetRow]] = {}
    for s in samples:
        by_lane.setdefault(s.lane or "*", []).append(s)

    eff_m1 = mismatches_i1
    eff_m2 = mismatches_i2 if any(s.index2 for s in samples) else 0
    min_combined_dist: int | None = None

    for lane_key, lane_rows in by_lane.items():
        seen_pairs: dict[tuple[str, str], str] = {}
        for s in lane_rows:
            pair = (s.index, s.index2)
            if pair in seen_pairs:
                errors.append(
                    f"Duplicate index pair ({s.index}, {s.index2}) on lane '{lane_key}' shared by "
                    f"'{seen_pairs[pair]}' and '{s.sample_id}'."
                )
            seen_pairs[pair] = s.sample_id

        for i in range(len(lane_rows)):
            for j in range(i + 1, len(lane_rows)):
                a, b = lane_rows[i], lane_rows[j]
                d1 = _hamming(a.index, b.index)
                d2 = _hamming(a.index2, b.index2) if (a.index2 and b.index2) else 0
                comb = d1 + d2
                if min_combined_dist is None or comb < min_combined_dist:
                    min_combined_dist = comb
                # bcl-convert collision threshold: two dual-indexed samples collide if BOTH
                # i7 distance <= 2*m1 AND i5 distance <= 2*m2 (or combined <= 2*(m1+m2) under strict checks)
                i1_close = d1 <= 2 * eff_m1
                i2_close = (not a.index2 and not b.index2) or (d2 <= 2 * eff_m2)
                if i1_close and i2_close:
                    msg = (
                        f"Index collision risk on lane '{lane_key}': '{a.sample_id}' ({a.index}+{a.index2}) "
                        f"vs '{b.sample_id}' ({b.index}+{b.index2}) have Hamming dist (i7={d1}, i5={d2}) "
                        f"which violates BarcodeMismatches=({eff_m1}, {eff_m2})."
                    )
                    if auto_adjust_mismatches and comb >= 1:
                        eff_m1 = 0 if d1 <= 2 * eff_m1 and d1 > 0 else eff_m1
                        eff_m2 = 0 if (a.index2 and b.index2 and d2 <= 2 * eff_m2 and d2 > 0) else eff_m2
                        warnings.append(msg + f" Auto-tightened mismatches to ({eff_m1}, {eff_m2}).")
                    else:
                        errors.append(msg)

    # 4. NextSeq/NovaSeq 2-channel dark-cycle ('G') check
    is_two_ch = bcl_meta.is_two_channel if bcl_meta is not None else True
    if is_two_ch and samples:
        for s in samples:
            if s.index and set(s.index) == {"G"}:
                warnings.append(f"Sample '{s.sample_id}': Index '{s.index}' is all-G (dark on 2-channel chemistry!).")
            if s.index2 and set(s.index2) == {"G"}:
                warnings.append(f"Sample '{s.sample_id}': Index2 '{s.index2}' is all-G (dark on 2-channel chemistry!).")
        # Check if every sample has 'G' at any single index cycle position
        max_i1 = max((len(s.index) for s in samples), default=0)
        for pos in range(max_i1):
            bases = {s.index[pos] for s in samples if len(s.index) > pos}
            if bases == {"G"}:
                warnings.append(f"Index1 cycle {pos + 1} is 100% 'G' across all samples (dark-cycle risk on 2-channel SBS).")
        max_i2 = max((len(s.index2) for s in samples if s.index2), default=0)
        for pos in range(max_i2):
            bases = {s.index2[pos] for s in samples if len(s.index2) > pos}
            if bases == {"G"}:
                warnings.append(f"Index2 cycle {pos + 1} is 100% 'G' across all samples (dark-cycle risk on 2-channel SBS).")

    # 5. i5 orientation advisory for NextSeq 2000 + legacy pooling sheet
    if (
        bcl_meta is not None
        and bcl_meta.i5_is_reverse_complement is True
        and parsed.source_format == "pooling_sheet"
    ):
        warnings.append(
            "RunInfo.xml has Index2 IsReverseComplement='Y' (NextSeq 1000/2000). bcl-convert v2 automatically "
            "reverse-complements Index2 — run `bclconvert probe` (1-tile test) to confirm legacy sheet Index2 orientation."
        )

    # 6. Validate structured Assay dropdown values when supplied
    for s in samples:
        if s.assay and s.assay.strip().lower() not in ASSAY_TO_PIPELINE:
            warnings.append(
                f"Sample '{s.sample_id}': unrecognized Assay '{s.assay}' "
                f"(expected one of: {', '.join(VALID_ASSAYS)})."
            )

    n_with_notes = sum(1 for s in samples if s.pipeline_notes)
    if samples and n_with_notes == 0:
        warnings.append(
            "No rows have `Assay`/`pipeline_notes` populated yet (optional for bcl-convert, recommended for zero-touch seqtoscore handoff)."
        )

    return ValidationReport(
        ok=len(errors) == 0,
        n_samples=len(samples),
        n_with_pipeline_notes=n_with_notes,
        n_renamed=len(parsed.renames),
        mixed_index_lengths=mixed_lengths,
        global_override_cycles=global_override,
        uses_per_sample_override_cycles=uses_per_sample_override,
        barcode_mismatches_i1=eff_m1,
        barcode_mismatches_i2=eff_m2,
        min_hamming_distance=min_combined_dist,
        errors=errors,
        warnings=warnings,
        renames=list(parsed.renames),
        index_length_summary=len_counts,
    )


def render_bclconvert_samplesheet(
    parsed: ParsedPoolingSheet,
    report: ValidationReport,
    *,
    bcl_meta: BclRunMetadata | None = None,
    run_name: str | None = None,
    software_version: str = "4.4.6",
    no_lane_splitting: bool = True,
    create_fastq_for_index_reads: bool = False,
    include_custom_columns: bool = True,
    adapter_read1: str | None = None,
    adapter_read2: str | None = None,
) -> str:
    """Render a strict bcl-convert v2 SampleSheet.csv string."""
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")

    eff_run_name = run_name or (bcl_meta.run_id if bcl_meta is not None else Path(parsed.source_path).stem)
    platform = bcl_meta.instrument_type if bcl_meta is not None else "NextSeq 2000"

    w.writerow(["[Header]"])
    w.writerow(["FileFormatVersion", "2"])
    w.writerow(["RunName", eff_run_name])
    w.writerow(["InstrumentPlatform", platform])
    w.writerow([])

    w.writerow(["[BCLConvert_Settings]"])
    w.writerow(["SoftwareVersion", software_version])
    w.writerow(["FastqCompressionFormat", "gzip"])
    w.writerow(["NoLaneSplitting", "true" if no_lane_splitting else "false"])
    w.writerow(["CreateFastqForIndexReads", "1" if create_fastq_for_index_reads else "0"])
    w.writerow(["BarcodeMismatchesIndex1", str(report.barcode_mismatches_i1)])
    if any(s.index2 for s in parsed.samples):
        w.writerow(["BarcodeMismatchesIndex2", str(report.barcode_mismatches_i2)])
    if report.global_override_cycles and not report.uses_per_sample_override_cycles:
        w.writerow(["OverrideCycles", report.global_override_cycles])
    if adapter_read1:
        w.writerow(["AdapterRead1", adapter_read1])
    if adapter_read2:
        w.writerow(["AdapterRead2", adapter_read2])
    w.writerow([])

    w.writerow(["[BCLConvert_Data]"])
    has_lanes = any(s.lane for s in parsed.samples)
    has_i2 = any(s.index2 for s in parsed.samples)
    has_proj = any(s.sample_project for s in parsed.samples)
    has_structured = any(
        s.assay or s.library or s.condition or s.channel_bin or s.rep or s.extra_notes
        for s in parsed.samples
    )

    cols: list[str] = []
    if has_lanes:
        cols.append("Lane")
    cols.append("Sample_ID")
    cols.append("Index")
    if has_i2:
        cols.append("Index2")
    if report.uses_per_sample_override_cycles:
        cols.append("OverrideCycles")
    if has_proj:
        cols.append("Sample_Project")
    if include_custom_columns:
        if has_structured:
            cols.extend(
                [
                    "custom_assay",
                    "custom_library",
                    "custom_condition",
                    "custom_channel_bin",
                    "custom_rep",
                    "custom_extra_notes",
                ]
            )
        cols.extend(
            [
                "custom_pipeline_notes",
                "custom_requested_reads_m",
                "custom_raw_sample_name",
                "custom_index_primer_set",
            ]
        )

    w.writerow(cols)
    for s in parsed.samples:
        row_out: list[str] = []
        if has_lanes:
            row_out.append(s.lane)
        row_out.append(s.sample_id)
        row_out.append(s.index)
        if has_i2:
            row_out.append(s.index2)
        if report.uses_per_sample_override_cycles:
            row_out.append(s.override_cycles)
        if has_proj:
            row_out.append(sanitize_sample_id(s.sample_project) if s.sample_project else "")
        if include_custom_columns:
            if has_structured:
                row_out.extend(
                    [
                        _clean_custom_value(s.assay),
                        _clean_custom_value(s.library),
                        _clean_custom_value(s.condition),
                        _clean_custom_value(s.channel_bin),
                        _clean_custom_value(s.rep),
                        _clean_custom_value(s.extra_notes),
                    ]
                )
            row_out.extend(
                [
                    _clean_custom_value(s.pipeline_notes),
                    "" if s.requested_reads_m is None else f"{s.requested_reads_m:g}",
                    _clean_custom_value(s.raw_sample_id),
                    _clean_custom_value(s.index_primer_set),
                ]
            )
        w.writerow(row_out)

    return buf.getvalue()


def write_bclconvert_samplesheet(
    parsed: ParsedPoolingSheet,
    report: ValidationReport,
    output_path: Path,
    **kwargs: Any,
) -> Path:
    """Write strict bcl-convert v2 SampleSheet.csv to disk."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = render_bclconvert_samplesheet(parsed, report, **kwargs)
    out.write_text(text, encoding="utf-8")
    return out
