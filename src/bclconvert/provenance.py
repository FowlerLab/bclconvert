"""Demux provenance tracking, strict FASTQ verification, and NFS-safe runs.tsv / runs.html primary record."""

from __future__ import annotations

import csv
import getpass
import hashlib
import html
import io
import json
import os
import re
import socket
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from bclconvert import __version__
from bclconvert.bcl_meta import BclRunMetadata, inspect_bcl_dir

PROVENANCE_FILENAME = "provenance.json"
_GZIP_MAGIC = b"\x1f\x8b"


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_shared(path: Path, text: str) -> None:
    """Write atomically with user+PID-scoped temp file and 0o664 permissions for shared NFS dirs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    user = re.sub(r"[^A-Za-z0-9._-]+", "_", getpass.getuser() or "user")
    tmp = path.parent / f".{path.name}.tmp.{user}.{os.getpid()}"
    tmp.write_text(text, encoding="utf-8")
    try:
        os.chmod(tmp, 0o664)
    except OSError:
        pass
    os.replace(tmp, path)


def _git_commit_short() -> str | None:
    try:
        pkg_dir = Path(__file__).resolve().parent
        out = subprocess.check_output(
            ["git", "-C", str(pkg_dir), "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=2,
        ).strip()
        return out or None
    except Exception:
        return None


def _file_meta(path: Path | None, *, hash_sha256: bool = False) -> dict[str, Any] | None:
    if path is None:
        return None
    p = Path(path).resolve()
    info: dict[str, Any] = {"path": str(p), "exists": p.exists()}
    if p.exists() and p.is_file():
        st = p.stat()
        info["size_bytes"] = int(st.st_size)
        info["mtime"] = int(st.st_mtime)
        if hash_sha256:
            h = hashlib.sha256()
            with p.open("rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            info["sha256"] = h.hexdigest()[:16]
    return info


def _find_sample_fastqs(demux_dir: Path, sample_id: str) -> tuple[Path | None, Path | None]:
    """Match bcl-convert FASTQ naming `<Sample_ID>_S<N>_R1_001.fastq.gz` / `_R2_001.fastq.gz`."""
    prefix = f"{sample_id}_S"
    cands = sorted(p for p in demux_dir.glob("*.fastq.gz") if p.name.startswith(prefix))
    r1 = next((p for p in cands if "_R1_" in p.name), None)
    r2 = next((p for p in cands if "_R2_" in p.name), None)
    return r1, r2


def write_demux_provenance(
    demux_dir: Path,
    *,
    bcl_meta: BclRunMetadata | None,
    qc_summary: dict[str, Any],
    bcl_convert_version: str = "unknown",
    bcl_convert_bin: str = "bcl-convert",
    command: list[str] | None = None,
    operator: str | None = None,
    status: str = "active",
    sheet_source: str = "",
    notes: str = "",
) -> Path:
    """Write <demux_dir>/provenance.json atomically for traceability and primary-record cataloging."""
    d = Path(demux_dir).resolve()
    prov_path = d / PROVENANCE_FILENAME
    now = _utc_now_iso()

    prev_created = now
    if prov_path.is_file():
        try:
            old = json.loads(prov_path.read_text(encoding="utf-8"))
            prev_created = (old.get("run") or {}).get("created_at") or now
        except Exception:
            pass

    fastqs_out: list[dict[str, Any]] = []
    for s in qc_summary.get("samples") or []:
        sid = s["sample_id"]
        r1, r2 = _find_sample_fastqs(d, sid)
        fastqs_out.append(
            {
                "sample_id": sid,
                "project": s.get("project", ""),
                "reads": int(s.get("reads", 0)),
                "r1": _file_meta(r1, hash_sha256=False),
                "r2": _file_meta(r2, hash_sha256=False),
            }
        )

    bcl_dir_str = bcl_meta.bcl_dir if bcl_meta is not None else str(d.parent)
    bcl_status = "present" if (bcl_meta is not None and bcl_meta.bcl_files_present) else "unknown"
    eff_operator = (operator or "").strip() or getpass.getuser() or "unknown"

    ingest_info: dict[str, Any] | None = None
    ingest_path = Path(bcl_dir_str) / "ingest_manifest.json"
    if ingest_path.is_file():
        try:
            im = json.loads(ingest_path.read_text(encoding="utf-8"))
            ingest_info = {
                "path": str(ingest_path.resolve()),
                "source_dir": im.get("source_dir", ""),
                "verified": bool(im.get("verified")),
                "n_files": int(im.get("n_files") or 0),
                "total_bytes": int(im.get("total_bytes") or 0),
                "tree_sha256": im.get("tree_sha256", ""),
                "ingested_at": im.get("ingested_at", ""),
            }
        except Exception:
            ingest_info = None

    payload = {
        "schema_version": 1,
        "run": {
            "run_id": qc_summary.get("run_id") or (bcl_meta.run_id if bcl_meta else d.parent.name),
            "run_date": qc_summary.get("run_date") or (bcl_meta.run_date if bcl_meta else ""),
            "status": status,
            "operator": eff_operator,
            "instrument_id": qc_summary.get("instrument_id", ""),
            "instrument_type": qc_summary.get("instrument_type", ""),
            "flowcell_id": qc_summary.get("flowcell_id", ""),
            "kit_name": qc_summary.get("kit_name", ""),
            "read_structure": qc_summary.get("read_structure", ""),
            "bcl_dir": bcl_dir_str,
            "demux_dir": str(d),
            "bcl_status": bcl_status,
            "sheet_source": sheet_source,
            "notes": notes,
            "created_at": prev_created,
            "updated_at": now,
            "user": getpass.getuser(),
            "hostname": socket.gethostname(),
        },
        "software": {
            "name": "bclconvert",
            "version": __version__,
            "git_commit": _git_commit_short(),
            "bcl_convert_version": bcl_convert_version,
            "bcl_convert_bin": bcl_convert_bin,
            "command": command or [],
        },
        "inputs": {
            "sample_sheet": _file_meta(d / "SampleSheet.csv", hash_sha256=True),
            "pooling_sheet": _file_meta(d / "gsheet_pooling_sheet.csv", hash_sha256=True)
            if (d / "gsheet_pooling_sheet.csv").is_file()
            else None,
            "run_info_xml": _file_meta(Path(bcl_dir_str) / "RunInfo.xml", hash_sha256=True)
            if (Path(bcl_dir_str) / "RunInfo.xml").is_file()
            else None,
            "ingest_manifest": ingest_info,
        },
        "qc": {
            "n_samples": qc_summary.get("n_samples", 0),
            "n_zero_read_samples": qc_summary.get("n_zero_read_samples", 0),
            "n_with_pipeline_notes": qc_summary.get("n_with_pipeline_notes", 0),
            "total_pf_reads": qc_summary.get("total_pf_reads", 0),
            "demuxed_reads": qc_summary.get("demuxed_reads", 0),
            "undetermined_reads": qc_summary.get("undetermined_reads", 0),
            "demux_pct": qc_summary.get("demux_pct", 0.0),
            "undetermined_pct": qc_summary.get("undetermined_pct", 0.0),
            "expected_phix_pct": qc_summary.get("expected_phix_pct"),
            "q30_pct": qc_summary.get("q30_pct"),
            "mean_q": qc_summary.get("mean_q"),
            "index_hopping_pct": qc_summary.get("index_hopping_pct"),
            "projects": [p["project"] for p in (qc_summary.get("projects") or []) if p.get("project")],
            "warnings": qc_summary.get("warnings") or [],
            "qc_report_html": "qc/demux_qc_report.html",
            "qc_summary_pdf": "qc/demux_qc_summary.pdf",
            "summary_json": "qc/summary.json",
        },
        "fastqs": fastqs_out,
    }
    _atomic_write_shared(prov_path, json.dumps(payload, indent=2) + "\n")
    return prov_path


def _is_valid_gzip(path: Path) -> bool:
    try:
        with path.open("rb") as fh:
            return fh.read(2) == _GZIP_MAGIC
    except OSError:
        return False


def verify_demux(
    demux_dir: Path,
    *,
    allow_zero_reads: bool = False,
) -> dict[str, Any]:
    """Verify integrity of SampleSheet, Reports, QC bundle, and every sample FASTQ in demux_dir."""
    d = Path(demux_dir).resolve()
    prov_path = d / PROVENANCE_FILENAME
    errors: list[str] = []
    warnings: list[str] = []

    if not prov_path.is_file():
        return {
            "demux_dir": str(d),
            "ok": False,
            "n_fastqs_checked": 0,
            "errors": [f"Missing {PROVENANCE_FILENAME} in {d}"],
            "warnings": [],
        }

    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    run_id = (prov.get("run") or {}).get("run_id", d.parent.name)

    # Check required metadata & QC files
    for rel in (
        "SampleSheet.csv",
        "Reports/Demultiplex_Stats.csv",
        "qc/summary.json",
        "qc/demux_qc_report.html",
        "qc/demux_qc_summary.pdf",
    ):
        p = d / rel
        if not p.is_file() or p.stat().st_size == 0:
            errors.append(f"Missing or empty required file: {p}")

    # Verify SampleSheet SHA-256 unchanged
    ss_meta = (prov.get("inputs") or {}).get("sample_sheet") or {}
    if ss_meta.get("sha256") and (d / "SampleSheet.csv").is_file():
        cur_sha = (_file_meta(d / "SampleSheet.csv", hash_sha256=True) or {}).get("sha256")
        if cur_sha != ss_meta["sha256"]:
            errors.append(
                f"SampleSheet.csv SHA-256 changed since demux ({ss_meta['sha256']} -> {cur_sha})."
            )

    # Ensure Undetermined FASTQs are isolated in undetermined/
    stray_undets = [p.name for p in d.glob("Undetermined_*.fastq.gz")]
    if stray_undets:
        warnings.append(
            f"Undetermined FASTQs found at top level of demux/ ({', '.join(stray_undets)}); isolate into undetermined/."
        )

    # Verify per-sample FASTQs
    n_checked = 0
    for rec in prov.get("fastqs") or []:
        sid = rec.get("sample_id", "unknown")
        reads = int(rec.get("reads", 0))
        if reads == 0:
            msg = f"Sample '{sid}' has 0 demultiplexed reads."
            if allow_zero_reads:
                warnings.append(msg)
            else:
                errors.append(msg)
        for mate in ("r1", "r2"):
            mrec = rec.get(mate)
            if not mrec or not mrec.get("path"):
                if mate == "r1":
                    errors.append(f"Sample '{sid}': missing R1 FASTQ record.")
                continue
            fp = Path(mrec["path"])
            n_checked += 1
            if not fp.is_file():
                errors.append(f"Sample '{sid}' {mate.upper()}: missing file on disk ({fp})")
                continue
            st = fp.stat()
            if st.st_size == 0:
                errors.append(f"Sample '{sid}' {mate.upper()}: 0-byte file ({fp})")
            elif not _is_valid_gzip(fp):
                errors.append(f"Sample '{sid}' {mate.upper()}: invalid gzip header ({fp})")
            exp_sz = mrec.get("size_bytes")
            if exp_sz is not None and int(st.st_size) != int(exp_sz):
                errors.append(
                    f"Sample '{sid}' {mate.upper()}: size changed ({exp_sz} -> {st.st_size} bytes) at {fp}"
                )

    return {
        "run_id": run_id,
        "demux_dir": str(d),
        "ok": len(errors) == 0,
        "n_fastqs_checked": n_checked,
        "errors": errors,
        "warnings": warnings,
    }


# ---------------------------------------------------------------------------
# Central NFS-Safe Illumina Primary Record Catalog (`runs.tsv` + `runs.html`)
# ---------------------------------------------------------------------------

RUN_CATALOG_COLUMNS = [
    "run_id",
    "status",
    "run_date",
    "operator",
    "instrument_type",
    "kit_name",
    "flowcell_id",
    "read_structure",
    "n_samples",
    "n_zero_read_samples",
    "total_pf_reads_m",
    "demux_pct",
    "undetermined_pct",
    "expected_phix_pct",
    "q30_pct",
    "index_hopping_pct",
    "projects",
    "bcl_status",
    "bcl_convert_version",
    "updated_at",
    "demux_dir",
    "sample_sheet",
    "qc_report_html",
    "sheet_source",
    "warnings",
    "notes",
]


def _render_runs_html(rows: list[dict[str, Any]], root: Path, built_at: str) -> str:
    n_runs = len(rows)
    n_samples = sum(int(r["n_samples"] or 0) for r in rows)
    tot_pf_b = sum(float(r["total_pf_reads_m"] or 0.0) for r in rows) / 1000.0
    n_bcl_present = sum(1 for r in rows if r["bcl_status"] == "present")

    statuses = sorted({r["status"] for r in rows if r["status"]})
    instruments = sorted({r["instrument_type"] for r in rows if r["instrument_type"]})
    operators = sorted({r["operator"] for r in rows if r["operator"]})

    def _opts(vals: list[str]) -> str:
        return "".join(f'<option value="{html.escape(v)}">{html.escape(v)}</option>' for v in vals)

    row_parts: list[str] = []
    for r in rows:
        st = r["status"] or "active"
        badge_cls = f"badge badge-{re.sub(r'[^a-z]', '', st.lower())}"
        bcl_st = r["bcl_status"] or "unknown"
        bcl_cls = f"badge badge-bcl-{re.sub(r'[^a-z]', '', bcl_st.lower())}"
        qc_link = html.escape(r["qc_report_html"])
        ss_link = html.escape(r["sample_sheet"])
        search_blob = " ".join(
            str(r.get(k, ""))
            for k in (
                "run_id",
                "run_date",
                "operator",
                "instrument_type",
                "kit_name",
                "flowcell_id",
                "projects",
                "sheet_source",
                "notes",
                "warnings",
                "status",
                "bcl_status",
            )
        ).lower()
        q30_s = f"{float(r['q30_pct']):.1f}%" if r["q30_pct"] not in ("", None) else ""
        phix_s = f" (PhiX {float(r['expected_phix_pct']):.1f}%)" if r["expected_phix_pct"] not in ("", None) else ""
        row_parts.append(
            f'<tr data-status="{html.escape(st)}" data-inst="{html.escape(r["instrument_type"])}" '
            f'data-op="{html.escape(r["operator"])}" data-search="{html.escape(search_blob)}">'
            f'<td><strong class="mono">{html.escape(r["run_id"])}</strong>'
            + (f'<div class="sub">{html.escape(r["sheet_source"])}</div>' if r["sheet_source"] else "")
            + "</td>"
            f'<td><span class="{badge_cls}">{html.escape(st)}</span></td>'
            f'<td>{html.escape(r["run_date"])}</td>'
            f'<td>{html.escape(r["operator"])}</td>'
            f'<td>{html.escape(r["instrument_type"])}<div class="sub">{html.escape(r["kit_name"])} · {html.escape(r["read_structure"])}</div></td>'
            f'<td class="num">{html.escape(str(r["n_samples"]))}</td>'
            f'<td class="num">{float(r["total_pf_reads_m"]):.1f}M</td>'
            f'<td class="num">{float(r["demux_pct"]):.1f}%</td>'
            f'<td class="num">{float(r["undetermined_pct"]):.1f}%<div class="sub">{html.escape(phix_s.strip())}</div></td>'
            f'<td class="num">{q30_s}</td>'
            f'<td>{html.escape(r["projects"])}</td>'
            f'<td><span class="{bcl_cls}">{html.escape(bcl_st)}</span></td>'
            f'<td><a href="{qc_link}">QC</a> · <a href="{ss_link}">Sheet</a></td>'
            f"</tr>"
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Fowler Lab Illumina Run Primary Record (runs.html)</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #1e293b; background: #f8fafc; }}
  h1 {{ margin: 0 0 4px 0; font-size: 22px; }}
  .meta {{ color: #64748b; font-size: 13px; margin-bottom: 18px; }}
  .kpis {{ display: flex; gap: 14px; flex-wrap: wrap; margin-bottom: 18px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 18px; min-width: 140px; }}
  .kpi .val {{ font-size: 22px; font-weight: 700; color: #0f172a; }}
  .kpi .lbl {{ font-size: 12px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .controls {{ display: flex; gap: 10px; flex-wrap: wrap; margin-bottom: 14px; align-items: center; }}
  input, select {{ padding: 7px 10px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; background: #fff; }}
  input {{ min-width: 300px; }}
  .count-lbl {{ font-size: 13px; color: #475569; margin-left: auto; }}
  .table-wrap {{ overflow-x: auto; background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 13px; }}
  th {{ background: #f1f5f9; text-align: left; padding: 9px 10px; border-bottom: 1px solid #cbd5e1; position: sticky; top: 0; white-space: nowrap; }}
  td {{ padding: 8px 10px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
  tr:hover {{ background: #f8fafc; }}
  .num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; color: #0f172a; }}
  .sub {{ font-size: 11px; color: #64748b; margin-top: 2px; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .badge-active {{ background: #dbeafe; color: #1e40af; }}
  .badge-canonical {{ background: #dcfce7; color: #166534; }}
  .badge-superseded {{ background: #fef3c7; color: #92400e; }}
  .badge-test {{ background: #e2e8f0; color: #475569; }}
  .badge-bcl-present {{ background: #e0f2fe; color: #075985; }}
  .badge-bcl-pruned {{ background: #f1f5f9; color: #475569; }}
  .badge-bcl-unknown {{ background: #f1f5f9; color: #64748b; }}
  a {{ color: #2563eb; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<h1>Fowler Lab Illumina Run Primary Record</h1>
<div class="meta">Root: <code>{html.escape(str(root))}</code> · Built: {html.escape(built_at)} · <a href="runs.tsv">Download runs.tsv</a></div>
<div class="kpis">
  <div class="kpi"><div class="val">{n_runs}</div><div class="lbl">Illumina Runs</div></div>
  <div class="kpi"><div class="val">{n_samples:,}</div><div class="lbl">Total Samples</div></div>
  <div class="kpi"><div class="val">{tot_pf_b:.2f}B</div><div class="lbl">Total PF Reads</div></div>
  <div class="kpi"><div class="val">{n_bcl_present}</div><div class="lbl">Raw BCLs Present</div></div>
</div>
<div class="controls">
  <input id="q" type="search" placeholder="Search run ID, project, library, kit, flowcell, operator, notes..." oninput="filterRows()">
  <select id="fStatus" onchange="filterRows()"><option value="">All statuses</option>{_opts(statuses)}</select>
  <select id="fInst" onchange="filterRows()"><option value="">All instruments</option>{_opts(instruments)}</select>
  <select id="fOp" onchange="filterRows()"><option value="">All operators</option>{_opts(operators)}</select>
  <span class="count-lbl" id="visCount">Showing {n_runs} of {n_runs}</span>
</div>
<div class="table-wrap">
<table>
  <thead>
    <tr>
      <th>Run ID</th><th>Status</th><th>Date</th><th>Operator</th><th>Instrument / Kit</th>
      <th class="num">Samples</th><th class="num">PF Reads</th><th class="num">Demux %</th>
      <th class="num">Undet %</th><th class="num">≥Q30</th><th>Projects</th><th>BCLs</th><th>Links</th>
    </tr>
  </thead>
  <tbody id="tbody">{"".join(row_parts)}</tbody>
</table>
</div>
<script>
function filterRows() {{
  const q = document.getElementById('q').value.trim().toLowerCase();
  const st = document.getElementById('fStatus').value;
  const inst = document.getElementById('fInst').value;
  const op = document.getElementById('fOp').value;
  const rows = document.querySelectorAll('#tbody tr');
  let shown = 0;
  for (const tr of rows) {{
    const ok = (!st || tr.dataset.status === st)
            && (!inst || tr.dataset.inst === inst)
            && (!op || tr.dataset.op === op)
            && (!q || tr.dataset.search.includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }}
  document.getElementById('visCount').textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
</script>
</body>
</html>
"""


def build_run_catalog(
    illumina_root: Path,
    *,
    output_dir: Path | None = None,
) -> dict[str, Any]:
    """Scan all demux provenance.json files under raw_data/illumina/ and atomically emit runs.tsv + runs.html."""
    root = Path(illumina_root).resolve()
    out_dir = Path(output_dir).resolve() if output_dir is not None else root
    out_dir.mkdir(parents=True, exist_ok=True)

    prov_files = sorted(
        p
        for p in root.rglob(PROVENANCE_FILENAME)
        if not any(part.startswith(".") for part in p.relative_to(root).parts)
    )

    rows: list[dict[str, Any]] = []
    skipped: list[str] = []

    for pfile in prov_files:
        try:
            prov = json.loads(pfile.read_text(encoding="utf-8"))
        except Exception as exc:
            skipped.append(f"{pfile}: {exc}")
            continue

        run = prov.get("run") or {}
        sw = prov.get("software") or {}
        qc = prov.get("qc") or {}
        demux_dir = pfile.parent

        try:
            rel_demux = os.path.relpath(demux_dir, out_dir)
        except ValueError:
            rel_demux = str(demux_dir)

        # Live-check whether raw BCL files are still present in the parent run directory
        bcl_status = run.get("bcl_status", "unknown")
        bcl_parent = Path(run.get("bcl_dir") or demux_dir.parent)
        if (bcl_parent / "RunInfo.xml").is_file():
            try:
                live_meta = inspect_bcl_dir(bcl_parent)
                bcl_status = "present" if live_meta.bcl_files_present else "pruned"
            except Exception:
                pass

        rows.append(
            {
                "run_id": run.get("run_id", demux_dir.parent.name),
                "status": run.get("status", "active"),
                "run_date": run.get("run_date", ""),
                "operator": run.get("operator", run.get("user", "")),
                "instrument_type": run.get("instrument_type", ""),
                "kit_name": run.get("kit_name", ""),
                "flowcell_id": run.get("flowcell_id", ""),
                "read_structure": run.get("read_structure", ""),
                "n_samples": qc.get("n_samples", 0),
                "n_zero_read_samples": qc.get("n_zero_read_samples", 0),
                "total_pf_reads_m": round(float(qc.get("total_pf_reads", 0)) / 1e6, 2),
                "demux_pct": qc.get("demux_pct", 0.0),
                "undetermined_pct": qc.get("undetermined_pct", 0.0),
                "expected_phix_pct": "" if qc.get("expected_phix_pct") is None else qc["expected_phix_pct"],
                "q30_pct": "" if qc.get("q30_pct") is None else qc["q30_pct"],
                "index_hopping_pct": "" if qc.get("index_hopping_pct") is None else qc["index_hopping_pct"],
                "projects": "; ".join(qc.get("projects") or []),
                "bcl_status": bcl_status,
                "bcl_convert_version": sw.get("bcl_convert_version", ""),
                "updated_at": run.get("updated_at", ""),
                "demux_dir": rel_demux,
                "sample_sheet": str(Path(rel_demux) / "SampleSheet.csv"),
                "qc_report_html": str(Path(rel_demux) / (qc.get("qc_report_html") or "qc/demux_qc_report.html")),
                "sheet_source": run.get("sheet_source", ""),
                "warnings": "; ".join(qc.get("warnings") or []),
                "notes": run.get("notes", ""),
            }
        )

    rows.sort(key=lambda r: (r["run_date"], r["updated_at"], r["run_id"]), reverse=True)

    built_at = _utc_now_iso()
    tsv_path = out_dir / "runs.tsv"
    html_path = out_dir / "runs.html"

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=RUN_CATALOG_COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    _atomic_write_shared(tsv_path, buf.getvalue())
    _atomic_write_shared(html_path, _render_runs_html(rows, root, built_at))

    return {
        "illumina_root": str(root),
        "tsv_path": str(tsv_path),
        "html_path": str(html_path),
        "n_runs": len(rows),
        "skipped": skipped,
    }
