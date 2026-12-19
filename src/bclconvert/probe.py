"""Empirical 1-tile bcl-convert pre-flight probe (catches i5 revcomp & OverrideCycles issues in ~15s)."""

from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from bclconvert.bcl_meta import BclRunMetadata, inspect_bcl_dir
from bclconvert.sheet import SampleSheetRow, parse_sample_sheet, reverse_complement


@dataclass
class OrientationMatch:
    """Match count of unknown barcodes against sample sheet indices under one orientation."""

    orientation: str  # "as_is" | "revcomp_i5" | "revcomp_i7" | "revcomp_both"
    n_samples_matched: int
    matched_unknown_reads: int
    pct_of_tile_reads: float
    matched_groups: dict[str, int] = field(default_factory=dict)


@dataclass
class ProbeResult:
    """Structured diagnosis from a 1-tile empirical bcl-convert dry run."""

    status: str  # "PASS" | "WARN_LOW_DEMUX" | "FAIL_ORIENTATION_FLIP" | "FAIL_ZERO_DEMUX"
    tile: str
    total_tile_reads: int
    demuxed_reads: int
    undetermined_reads: int
    demux_pct: float
    undetermined_pct: float
    n_samples_total: int
    n_samples_nonzero: int
    n_samples_zero: int
    zero_read_samples: list[str] = field(default_factory=list)
    recommended_action: str = ""
    recommended_revcomp_groups: list[str] = field(default_factory=list)
    orientation_checks: list[OrientationMatch] = field(default_factory=list)
    top_unknown_barcodes: list[dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["orientation_checks"] = [asdict(x) for x in self.orientation_checks]
        return d


def _hamming_eq(a: str, b: str, max_mm: int = 1) -> bool:
    if not a and not b:
        return True
    if not a or not b:
        return False
    n = min(len(a), len(b))
    mm = 0
    for c1, c2 in zip(a[:n], b[:n]):
        if c1 != c2:
            mm += 1
            if mm > max_mm:
                return False
    return True


def _parse_demux_stats_csv(path: Path) -> tuple[dict[str, int], int]:
    """Return ({SampleID: # Reads}, undetermined_reads) from Reports/Demultiplex_Stats.csv."""
    sample_reads: dict[str, int] = {}
    undetermined = 0
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            sid = (row.get("SampleID") or row.get("Sample_ID") or "").strip()
            reads_s = (row.get("# Reads") or row.get("Reads") or "0").replace(",", "").strip()
            try:
                n = int(float(reads_s))
            except ValueError:
                n = 0
            if sid.lower() == "undetermined":
                undetermined += n
            elif sid:
                sample_reads[sid] = sample_reads.get(sid, 0) + n
    return sample_reads, undetermined


def _parse_top_unknown_csv(path: Path) -> list[dict[str, Any]]:
    """Return list of {index, index2, reads} from Reports/Top_Unknown_Barcodes.csv."""
    out: list[dict[str, Any]] = []
    if not path.is_file():
        return out
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            i1 = (row.get("index") or row.get("Index") or "").strip().upper()
            i2 = (row.get("index2") or row.get("Index2") or "").strip().upper()
            reads_s = (row.get("# Reads") or row.get("Reads") or "0").replace(",", "").strip()
            try:
                n = int(float(reads_s))
            except ValueError:
                n = 0
            if i1 or i2:
                out.append({"index": i1, "index2": i2, "reads": n})
    return out


def analyze_probe_reports(
    reports_dir: Path,
    samples: list[SampleSheetRow],
    *,
    tile: str = "s_1_11101",
    i5_is_reverse_complement: bool | None = None,
    max_mismatch: int = 1,
) -> ProbeResult:
    """Analyze 1-tile bcl-convert Reports/ to empirically validate i7/i5 orientation and yield.

    Note on Top_Unknown_Barcodes.csv orientation:
      On NextSeq 1000/2000 (where RunInfo.xml has IsReverseComplement="Y" on Index2),
      bcl-convert writes Top_Unknown_Barcodes `index2` in the *physical read* orientation
      (i.e. reverse-complement of a correctly entered v2 SampleSheet `Index2`).
      Therefore, if a sample in the sheet accidentally has `Index2` already reverse-complemented
      (legacy bcl2fastq habit), bcl-convert revcomps it a second time and misses it — so the
      physical unknown `index2` matches `sample.index2` directly instead of `rc(sample.index2)`!
    """
    stats_path = Path(reports_dir) / "Demultiplex_Stats.csv"
    if not stats_path.is_file():
        raise FileNotFoundError(f"Demultiplex_Stats.csv not found in {reports_dir}")

    sample_reads, undetermined = _parse_demux_stats_csv(stats_path)
    top_unknown = _parse_top_unknown_csv(Path(reports_dir) / "Top_Unknown_Barcodes.csv")

    demuxed = sum(sample_reads.values())
    total = demuxed + undetermined
    demux_pct = (100.0 * demuxed / total) if total > 0 else 0.0
    undet_pct = (100.0 * undetermined / total) if total > 0 else 0.0

    zero_samples = [s.sample_id for s in samples if sample_reads.get(s.sample_id, 0) == 0]
    nonzero_count = len(samples) - len(zero_samples)

    # Convert physical Top_Unknown_Barcodes into the expected SampleSheet v2 orientation
    # so we can test whether flipping a sample's i7 or i5 makes it match the unknown pool.
    norm_unknown: list[tuple[str, str, int]] = []
    for u in top_unknown:
        ui1 = u["index"]
        ui2 = reverse_complement(u["index2"]) if (i5_is_reverse_complement and u["index2"]) else u["index2"]
        norm_unknown.append((ui1, ui2, u["reads"]))

    transforms = [
        ("as_is", lambda a, b: (a, b)),
        ("revcomp_i5", lambda a, b: (a, reverse_complement(b) if b else "")),
        ("revcomp_i7", lambda a, b: (reverse_complement(a) if a else "", b)),
        ("revcomp_both", lambda a, b: (reverse_complement(a) if a else "", reverse_complement(b) if b else "")),
    ]

    orient_results: list[OrientationMatch] = []
    for label, fn in transforms:
        matched_sids: set[str] = set()
        matched_groups: dict[str, int] = {}
        matched_reads = 0
        for ui1, ui2, ureads in norm_unknown:
            hit_sample: SampleSheetRow | None = None
            for s in samples:
                # Only look at samples that missed (or low reads) so we diagnose missing reads
                if sample_reads.get(s.sample_id, 0) > max(100, 0.002 * total) and label != "as_is":
                    continue
                ti1, ti2 = fn(s.index, s.index2)
                if _hamming_eq(ui1, ti1, max_mm=max_mismatch) and (
                    not ti2 or _hamming_eq(ui2, ti2, max_mm=max_mismatch)
                ):
                    hit_sample = s
                    break
            if hit_sample is not None:
                matched_reads += ureads
                if hit_sample.sample_id not in matched_sids:
                    matched_sids.add(hit_sample.sample_id)
                    grp = hit_sample.sample_project or hit_sample.index_primer_set or "default"
                    matched_groups[grp] = matched_groups.get(grp, 0) + 1

        orient_results.append(
            OrientationMatch(
                orientation=label,
                n_samples_matched=len(matched_sids),
                matched_unknown_reads=matched_reads,
                pct_of_tile_reads=round((100.0 * matched_reads / total) if total > 0 else 0.0, 2),
                matched_groups=matched_groups,
            )
        )

    rc_i5_match = next(x for x in orient_results if x.orientation == "revcomp_i5")
    rc_i7_match = next(x for x in orient_results if x.orientation == "revcomp_i7")
    rc_both_match = next(x for x in orient_results if x.orientation == "revcomp_both")

    best_flip = max((rc_i5_match, rc_i7_match, rc_both_match), key=lambda x: (x.matched_unknown_reads, x.n_samples_matched))
    rec_groups: list[str] = []

    if best_flip.n_samples_matched > 0 and best_flip.pct_of_tile_reads >= 2.0:
        status = "FAIL_ORIENTATION_FLIP"
        rec_groups = sorted(best_flip.matched_groups.keys())
        flag = (
            "--revcomp-index2"
            if best_flip.orientation == "revcomp_i5"
            else "--revcomp-index1"
            if best_flip.orientation == "revcomp_i7"
            else "--revcomp-index1 --revcomp-index2"
        )
        rec = (
            f"Detected {best_flip.n_samples_matched} sample(s) in Top_Unknown_Barcodes matching `{best_flip.orientation}` "
            f"({best_flip.pct_of_tile_reads:.1f}% of tile reads; groups: {', '.join(rec_groups)}). "
            f"Re-run `bclconvert convert-sheet` with `{flag}` (or `--revcomp-i5-project <group>`) and re-probe."
        )
    elif total == 0 or demuxed == 0:
        status = "FAIL_ZERO_DEMUX"
        rec = (
            "0% of tile reads demultiplexed. Check Top_Unknown_Barcodes.csv against expected indices, "
            "verify OverrideCycles / index lengths, and confirm the right Google Sheet tab was used."
        )
    elif demux_pct < 60.0 or len(zero_samples) > 0:
        status = "WARN_LOW_DEMUX"
        rec = (
            f"Demux yield on tile {tile} is {demux_pct:.1f}% with {len(zero_samples)} zero-read sample(s). "
            "Review Top_Unknown_Barcodes.csv and expected PhiX % before launching the full flowcell."
        )
    else:
        status = "PASS"
        rec = (
            f"Tile {tile} looks healthy ({demux_pct:.1f}% demuxed, {nonzero_count}/{len(samples)} samples present). "
            "Safe to submit full SGE demux job."
        )

    return ProbeResult(
        status=status,
        tile=tile,
        total_tile_reads=total,
        demuxed_reads=demuxed,
        undetermined_reads=undetermined,
        demux_pct=round(demux_pct, 2),
        undetermined_pct=round(undet_pct, 2),
        n_samples_total=len(samples),
        n_samples_nonzero=nonzero_count,
        n_samples_zero=len(zero_samples),
        zero_read_samples=zero_samples,
        recommended_action=rec,
        recommended_revcomp_groups=rec_groups,
        orientation_checks=orient_results,
        top_unknown_barcodes=top_unknown[:15],
    )


def run_bcl_probe(
    bcl_dir: Path,
    sample_sheet_path: Path,
    *,
    tile: str | None = None,
    bcl_convert_bin: str = "bcl-convert",
    threads: int = 2,
    keep_tmp_dir: Path | None = None,
) -> ProbeResult:
    """Execute a fast 1-tile bcl-convert dry run and return empirical orientation & yield diagnostics."""
    bcl_path = Path(bcl_dir).resolve()
    sheet_path = Path(sample_sheet_path).resolve()
    meta: BclRunMetadata = inspect_bcl_dir(bcl_path)
    parsed = parse_sample_sheet(sheet_path)

    eff_tile = tile or meta.first_tile or "s_1_11101"
    if shutil.which(bcl_convert_bin) is None:
        raise FileNotFoundError(
            f"`{bcl_convert_bin}` binary not found on PATH. On UW GS cluster, run on a compute node / qlogin "
            "after `module load bcl-convert/4.4.6`."
        )

    tmp_ctx = None
    if keep_tmp_dir is not None:
        out_dir = Path(keep_tmp_dir).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="bclconvert_probe_")
        out_dir = Path(tmp_ctx.name)

    try:
        cmd = [
            bcl_convert_bin,
            "--bcl-input-directory",
            str(bcl_path),
            "--output-directory",
            str(out_dir),
            "--sample-sheet",
            str(sheet_path),
            "--tiles",
            eff_tile,
            "--force",
            "--strict-mode",
            "false",
            "--no-lane-splitting",
            "true",
            "--bcl-num-conversion-threads",
            str(max(1, threads)),
            "--bcl-num-compression-threads",
            str(max(1, threads)),
            "--bcl-num-decompression-threads",
            str(max(1, threads)),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"bcl-convert 1-tile probe failed (exit {proc.returncode}):\n"
                f"STDERR:\n{proc.stderr[-2000:]}\nSTDOUT:\n{proc.stdout[-1000:]}"
            )
        return analyze_probe_reports(
            out_dir / "Reports",
            parsed.samples,
            tile=eff_tile,
            i5_is_reverse_complement=meta.i5_is_reverse_complement,
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()
