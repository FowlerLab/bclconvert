"""Demultiplexing QC parser, self-contained HTML report, and Slack-previewable multi-page QC PDF."""

from __future__ import annotations

import base64
import csv
import html
import io
import json
from pathlib import Path
from typing import Any

from bclconvert.bcl_meta import BclRunMetadata, inspect_bcl_dir
from bclconvert.sheet import ParsedPoolingSheet, parse_sample_sheet


def _to_int(val: Any) -> int:
    try:
        return int(float(str(val).replace(",", "").strip()))
    except Exception:
        return 0


def _to_float(val: Any) -> float | None:
    s = str(val or "").replace(",", "").rstrip("%").strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _parse_quality_metrics(path: Path) -> dict[str, dict[str, float]]:
    """Aggregate Quality_Metrics.csv per SampleID across lanes/reads -> {sid: {q30_pct, mean_q, yield_bp}}."""
    if not path.is_file():
        return {}
    acc: dict[str, dict[str, float]] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            sid = (row.get("SampleID") or row.get("Sample_ID") or "").strip()
            if not sid:
                continue
            y = _to_float(row.get("Yield")) or 0.0
            y_q30 = _to_float(row.get("YieldQ30"))
            pct_q30 = _to_float(row.get("% Q30"))
            qsum = _to_float(row.get("Quality Score Sum"))
            mean_q = _to_float(row.get("Mean Quality Score (PF)"))

            cur = acc.setdefault(
                sid,
                {"yield": 0.0, "yield_q30": 0.0, "qsum": 0.0, "q30_vals": 0.0, "mq_vals": 0.0, "n": 0.0},
            )
            cur["yield"] += y
            if y_q30 is not None:
                cur["yield_q30"] += y_q30
            elif pct_q30 is not None and y > 0:
                frac = pct_q30 if pct_q30 <= 1.0 else pct_q30 / 100.0
                cur["yield_q30"] += y * frac
            if qsum is not None:
                cur["qsum"] += qsum
            elif mean_q is not None and y > 0:
                cur["qsum"] += mean_q * y
            if pct_q30 is not None:
                cur["q30_vals"] += pct_q30 * 100.0 if pct_q30 <= 1.0 else pct_q30
                cur["n"] += 1.0
            if mean_q is not None:
                cur["mq_vals"] += mean_q

    out: dict[str, dict[str, float]] = {}
    for sid, d in acc.items():
        if d["yield"] > 0:
            q30_pct = 100.0 * d["yield_q30"] / d["yield"]
            mean_q = d["qsum"] / d["yield"]
        elif d["n"] > 0:
            q30_pct = d["q30_vals"] / d["n"]
            mean_q = d["mq_vals"] / d["n"]
        else:
            q30_pct, mean_q = 0.0, 0.0
        out[sid] = {
            "yield_bp": d["yield"],
            "q30_pct": round(q30_pct, 2),
            "mean_q": round(mean_q, 2),
        }
    return out


def _parse_index_hopping(path: Path) -> tuple[int, int]:
    """Return (hopped_reads, total_index_reads) from Reports/Index_Hopping_Counts.csv if present."""
    if not path.is_file():
        return 0, 0
    hopped = 0
    total = 0
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            sid = (row.get("SampleID") or row.get("Sample_ID") or "").strip()
            reads = _to_int(row.get("# Reads") or row.get("Reads"))
            total += reads
            if not sid:
                hopped += reads
    return hopped, total


def _parse_top_unknown(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    out: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            i1 = (row.get("index") or row.get("Index") or "").strip().upper()
            i2 = (row.get("index2") or row.get("Index2") or "").strip().upper()
            reads = _to_int(row.get("# Reads") or row.get("Reads"))
            pct_all = _to_float(row.get("% of All Reads"))
            pct_unk = _to_float(row.get("% of Unknown Barcodes"))
            if i1 or i2:
                out.append(
                    {
                        "index": i1,
                        "index2": i2,
                        "barcode": f"{i1}+{i2}" if i2 else i1,
                        "reads": reads,
                        "pct_of_all": (pct_all * 100.0 if pct_all is not None and pct_all <= 1.0 else pct_all),
                        "pct_of_unknown": (pct_unk * 100.0 if pct_unk is not None and pct_unk <= 1.0 else pct_unk),
                    }
                )
    out.sort(key=lambda x: x["reads"], reverse=True)
    return out


def _fig_to_b64_png(fig: Any) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _build_plots(summary: dict[str, Any]) -> list[tuple[str, str]]:
    """Generate QC plots lazily via Matplotlib; returns [(title, base64_png), ...]."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plots: list[tuple[str, str]] = []
    samples: list[dict[str, Any]] = summary.get("samples") or []
    top_unk: list[dict[str, Any]] = summary.get("top_unknown_barcodes") or []

    # 1. Actual vs Requested Reads (M) per sample
    if samples:
        n = len(samples)
        fig_h = max(4.2, min(14.0, 0.28 * n + 1.8))
        fig, ax = plt.subplots(figsize=(9.5, fig_h))
        labels = [s["sample_id"] for s in samples]
        actual_m = [s["reads_m"] for s in samples]
        req_m = [s.get("requested_reads_m") for s in samples]
        projs = [s.get("project") or "Unassigned" for s in samples]
        uniq_projs = sorted(set(projs))
        cmap = plt.get_cmap("tab10")
        pcolors = {p: cmap(i % 10) for i, p in enumerate(uniq_projs)}
        colors = [pcolors[p] for p in projs]

        y = np.arange(n)
        ax.barh(y, actual_m, color=colors, alpha=0.88, height=0.72, label="Actual reads (M)")
        has_req = any(r is not None and r > 0 for r in req_m)
        if has_req:
            rx = [r for r in req_m if r is not None and r > 0]
            ry = [i for i, r in enumerate(req_m) if r is not None and r > 0]
            ax.scatter(rx, ry, color="#0f172a", marker="|", s=140, linewidths=2.0, zorder=5, label="Requested reads (M)")
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=7.5 if n > 25 else 8.5)
        ax.invert_yaxis()
        ax.set_xlabel("PF Reads (Millions)")
        ax.set_title("Per-Sample Demultiplexed Reads (Actual vs. Requested)", fontweight="bold")
        ax.grid(axis="x", linestyle="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # Compact legend for projects + requested marker
        from matplotlib.patches import Patch

        handles = [Patch(facecolor=pcolors[p], label=p) for p in uniq_projs[:8]]
        if has_req:
            handles.append(
                plt.Line2D([0], [0], color="#0f172a", marker="|", linestyle="None", markersize=9, markeredgewidth=2, label="Requested (M)")
            )
        ax.legend(handles=handles, fontsize=7.5, loc="lower right", framealpha=0.9)
        fig.tight_layout()
        plots.append(("Actual vs. Requested Reads per Sample", _fig_to_b64_png(fig)))
        plt.close(fig)

    # 2. Per-Sample Q30% & Perfect Index%
    if samples:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.0))
        q30s = [s["q30_pct"] for s in samples if s.get("q30_pct") is not None]
        perfs = [s["pct_perfect_index"] for s in samples if s.get("pct_perfect_index") is not None]
        x_idx = np.arange(len(samples))

        if q30s:
            ax1.bar(x_idx, [s.get("q30_pct") or 0.0 for s in samples], color="#2563eb", alpha=0.85)
            ax1.axhline(85.0, color="#dc2626", linestyle="--", linewidth=1.0, label="85% threshold")
            ax1.set_ylim(0, 102)
            ax1.set_ylabel("% Bases ≥ Q30")
            ax1.set_xlabel("Sample Index")
            ax1.set_title("Per-Sample % ≥ Q30", fontweight="bold")
            ax1.legend(fontsize=8)
            ax1.grid(axis="y", linestyle="--", alpha=0.35)
        else:
            ax1.text(0.5, 0.5, "Quality_Metrics.csv not available", ha="center", va="center")
            ax1.axis("off")

        if perfs:
            ax2.bar(x_idx, [s.get("pct_perfect_index") or 0.0 for s in samples], color="#059669", alpha=0.85)
            ax2.axhline(90.0, color="#d97706", linestyle="--", linewidth=1.0, label="90% reference")
            ax2.set_ylim(0, 102)
            ax2.set_ylabel("% Perfect Index Match")
            ax2.set_xlabel("Sample Index")
            ax2.set_title("Per-Sample % Perfect Index", fontweight="bold")
            ax2.legend(fontsize=8)
            ax2.grid(axis="y", linestyle="--", alpha=0.35)
        else:
            ax2.text(0.5, 0.5, "Perfect index stats not available", ha="center", va="center")
            ax2.axis("off")

        for a in (ax1, ax2):
            a.spines["top"].set_visible(False)
            a.spines["right"].set_visible(False)
        fig.tight_layout()
        plots.append(("Base Quality (% ≥Q30) & Index Match Rate", _fig_to_b64_png(fig)))
        plt.close(fig)

    # 3. Top Unknown Barcodes
    if top_unk:
        top = top_unk[:12]
        tot_pf = max(1, int(summary.get("total_pf_reads") or 1))
        fig, ax = plt.subplots(figsize=(9.5, 4.0))
        labels = [u["barcode"] for u in top]
        pcts = [100.0 * u["reads"] / tot_pf for u in top]
        y = np.arange(len(top))
        bar_cols = ["#dc2626" if p >= 2.0 else "#64748b" for p in pcts]
        ax.barh(y, pcts, color=bar_cols, alpha=0.88)
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontfamily="monospace", fontsize=8.5)
        ax.invert_yaxis()
        ax.set_xlabel("% of Total PF Reads")
        ax.set_title("Top Unknown Barcodes (Red ≥ 2% PF Reads — Check Missing/Flipped Index)", fontweight="bold")
        ax.grid(axis="x", linestyle="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        for i, (u, p) in enumerate(zip(top, pcts)):
            ax.text(p + 0.05, i, f"{u['reads']/1e6:.2f}M ({p:.2f}%)", va="center", fontsize=7.5, color="#334155")
        fig.tight_layout()
        plots.append(("Top Unknown Barcodes", _fig_to_b64_png(fig)))
        plt.close(fig)

    return plots


def _render_html_report(summary: dict[str, Any], plots: list[tuple[str, str]]) -> str:
    run_id = summary.get("run_id", "unknown")
    warns = summary.get("warnings") or []
    warn_html = ""
    if warns:
        items = "".join(f"<li>{html.escape(w)}</li>" for w in warns)
        warn_html = f'<div class="warn-box"><strong>QC Warnings ({len(warns)})</strong><ul>{items}</ul></div>'

    phix_str = (
        f"{summary['expected_phix_pct']:.1f}% exp"
        if summary.get("expected_phix_pct") is not None
        else "PhiX n/a"
    )
    q30_str = f"{summary['q30_pct']:.1f}%" if summary.get("q30_pct") is not None else "n/a"
    hop_str = f"{summary['index_hopping_pct']:.2f}%" if summary.get("index_hopping_pct") is not None else "n/a"

    plot_blocks = []
    for title, b64 in plots:
        plot_blocks.append(
            f'<div class="card"><h2>{html.escape(title)}</h2>'
            f'<img src="data:image/png;base64,{b64}" alt="{html.escape(title)}"></div>'
        )

    rows_html = []
    for s in summary.get("samples") or []:
        req_str = f"{s['requested_reads_m']:.1f}" if s.get("requested_reads_m") is not None else ""
        rat_str = f"{s['actual_to_requested']:.2f}x" if s.get("actual_to_requested") is not None else ""
        q30_s = f"{s['q30_pct']:.1f}%" if s.get("q30_pct") is not None else ""
        perf_s = f"{s['pct_perfect_index']:.1f}%" if s.get("pct_perfect_index") is not None else ""
        notes_badge = "yes" if s.get("has_pipeline_notes") else "no"
        w_str = "; ".join(s.get("warnings") or [])
        row_cls = " class='row-warn'" if w_str else ""
        rows_html.append(
            f"<tr{row_cls}>"
            f"<td><code>{html.escape(s['sample_id'])}</code></td>"
            f"<td>{html.escape(s.get('project') or '')}</td>"
            f"<td class='mono'>{html.escape(s.get('index') or '')}</td>"
            f"<td class='mono'>{html.escape(s.get('index2') or '')}</td>"
            f"<td class='num'>{s['reads_m']:.2f}</td>"
            f"<td class='num'>{req_str}</td>"
            f"<td class='num'>{rat_str}</td>"
            f"<td class='num'>{perf_s}</td>"
            f"<td class='num'>{q30_s}</td>"
            f"<td>{notes_badge}</td>"
            f"<td>{html.escape(w_str)}</td>"
            f"</tr>"
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>bclconvert Demux QC — {html.escape(run_id)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #1e293b; background: #f8fafc; }}
  h1 {{ margin: 0 0 4px 0; font-size: 22px; color: #0f172a; }}
  h2 {{ margin: 0 0 10px 0; font-size: 15px; color: #1e3a5f; }}
  .meta {{ color: #64748b; font-size: 13px; margin-bottom: 16px; }}
  .kpis {{ display: flex; gap: 12px; flex-wrap: wrap; margin-bottom: 16px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 10px 16px; min-width: 130px; }}
  .kpi .val {{ font-size: 20px; font-weight: 700; color: #0f172a; }}
  .kpi .lbl {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .warn-box {{ background: #fef3c7; border: 1px solid #f59e0b; border-radius: 8px; padding: 12px 16px; margin-bottom: 16px; font-size: 13px; color: #78350f; }}
  .warn-box ul {{ margin: 6px 0 0 18px; padding: 0; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 16px; margin-bottom: 16px; }}
  .card img {{ max-width: 100%; height: auto; display: block; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 12.5px; }}
  th {{ background: #f1f5f9; text-align: left; padding: 8px; border-bottom: 1px solid #cbd5e1; white-space: nowrap; }}
  td {{ padding: 6px 8px; border-bottom: 1px solid #f1f5f9; }}
  tr.row-warn {{ background: #fffbeb; }}
  .num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 11.5px; }}
</style>
</head>
<body>
<h1>bclconvert Demux QC — {html.escape(run_id)}</h1>
<div class="meta">
  Date: {html.escape(str(summary.get('run_date') or 'n/a'))} ·
  Instrument: {html.escape(str(summary.get('instrument_type') or 'n/a'))} ·
  Kit: {html.escape(str(summary.get('kit_name') or 'n/a'))} ·
  Reads: {html.escape(str(summary.get('read_structure') or 'n/a'))} ·
  Demux dir: <code>{html.escape(str(summary.get('demux_dir') or ''))}</code>
</div>
<div class="kpis">
  <div class="kpi"><div class="val">{summary['total_pf_reads']/1e6:.1f}M</div><div class="lbl">Total PF Reads</div></div>
  <div class="kpi"><div class="val">{summary['demux_pct']:.1f}%</div><div class="lbl">Demultiplexed</div></div>
  <div class="kpi"><div class="val">{summary['undetermined_pct']:.1f}%</div><div class="lbl">Undetermined ({phix_str})</div></div>
  <div class="kpi"><div class="val">{q30_str}</div><div class="lbl">Bases ≥ Q30</div></div>
  <div class="kpi"><div class="val">{summary['n_samples']}</div><div class="lbl">Samples ({summary['n_zero_read_samples']} zero)</div></div>
  <div class="kpi"><div class="val">{hop_str}</div><div class="lbl">Index Hopping</div></div>
</div>
{warn_html}
{"".join(plot_blocks)}
<div class="card">
  <h2>Per-Sample Demux Summary ({summary['n_samples']} samples)</h2>
  <table>
    <thead>
      <tr>
        <th>Sample_ID</th><th>Project</th><th>Index</th><th>Index2</th>
        <th class="num">Actual (M)</th><th class="num">Req (M)</th><th class="num">Act/Req</th>
        <th class="num">% Perfect</th><th class="num">% ≥Q30</th><th>pipeline_notes</th><th>Warnings</th>
      </tr>
    </thead>
    <tbody>{"".join(rows_html)}</tbody>
  </table>
</div>
</body>
</html>
"""


def build_demux_qc_pdf(summary: dict[str, Any], plots: list[tuple[str, str]], output_pdf: Path) -> Path:
    """Compile a native Slack-previewable multi-page QC PDF using pure Matplotlib (PdfPages)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    run_id = summary.get("run_id", "unknown")

    with PdfPages(output_pdf) as pdf:
        # Page 1: Run KPI header + QC Plots
        fig = plt.figure(figsize=(11, 8.5))
        fig.suptitle(f"bclconvert Demux QC — {run_id}", fontsize=14, fontweight="bold", color="#1a365d", y=0.97)
        q30_s = f"{summary['q30_pct']:.1f}%" if summary.get("q30_pct") is not None else "n/a"
        phix_s = f"{summary['expected_phix_pct']:.1f}%" if summary.get("expected_phix_pct") is not None else "n/a"
        subtitle = (
            f"Date: {summary.get('run_date') or 'n/a'}  |  {summary.get('instrument_type') or 'Illumina'} "
            f"{summary.get('kit_name') or ''}  |  Reads: {summary.get('read_structure') or 'n/a'}\n"
            f"Total PF: {summary['total_pf_reads']/1e6:.1f}M  |  Demuxed: {summary['demux_pct']:.1f}%  |  "
            f"Undetermined: {summary['undetermined_pct']:.1f}% (PhiX exp: {phix_s})  |  "
            f"≥Q30: {q30_s}  |  Samples: {summary['n_samples']} ({summary['n_zero_read_samples']} zero)"
        )
        fig.text(0.5, 0.91, subtitle, ha="center", va="top", fontsize=9.2, color="#334155")

        if plots:
            gs = fig.add_gridspec(2, 2, top=0.84, bottom=0.05, left=0.04, right=0.96, hspace=0.25, wspace=0.14)
            # Plot 0 spans top row or left column
            ax0 = fig.add_subplot(gs[:, 0])
            ax0.axis("off")
            img0 = mpimg.imread(io.BytesIO(base64.b64decode(plots[0][1])), format="png")
            ax0.imshow(img0)
            ax0.set_title(plots[0][0], fontsize=9.5, color="#1e3a5f", pad=4)

            if len(plots) >= 2:
                ax1 = fig.add_subplot(gs[0, 1])
                ax1.axis("off")
                img1 = mpimg.imread(io.BytesIO(base64.b64decode(plots[1][1])), format="png")
                ax1.imshow(img1)
                ax1.set_title(plots[1][0], fontsize=9.5, color="#1e3a5f", pad=4)

            if len(plots) >= 3:
                ax2 = fig.add_subplot(gs[1, 1])
                ax2.axis("off")
                img2 = mpimg.imread(io.BytesIO(base64.b64decode(plots[2][1])), format="png")
                ax2.imshow(img2)
                ax2.set_title(plots[2][0], fontsize=9.5, color="#1e3a5f", pad=4)
        pdf.savefig(fig)
        plt.close(fig)

        # Page 2+: Paginated Per-Sample Table (up to 32 rows/page)
        samples = summary.get("samples") or []
        per_page = 32
        col_labels = ["Sample_ID", "Project", "Index + Index2", "Act (M)", "Req (M)", "Act/Req", "% Perf", "% Q30", "Notes"]
        for page_i, start in enumerate(range(0, max(1, len(samples)), per_page), start=1):
            batch = samples[start : start + per_page]
            fig, ax = plt.subplots(figsize=(11, 8.5))
            ax.axis("off")
            ax.text(
                0.01,
                0.97,
                f"Per-Sample Demux Table — {run_id} (page {page_i})",
                fontsize=12.5,
                fontweight="bold",
                color="#1a365d",
                va="top",
            )
            table_rows = []
            for s in batch:
                idx_pair = f"{s.get('index', '')}+{s.get('index2', '')}" if s.get("index2") else s.get("index", "")
                req = f"{s['requested_reads_m']:.1f}" if s.get("requested_reads_m") is not None else "-"
                rat = f"{s['actual_to_requested']:.2f}x" if s.get("actual_to_requested") is not None else "-"
                perf = f"{s['pct_perfect_index']:.1f}%" if s.get("pct_perfect_index") is not None else "-"
                q30 = f"{s['q30_pct']:.1f}%" if s.get("q30_pct") is not None else "-"
                note = "; ".join(s.get("warnings") or []) or ("OK" if s.get("has_pipeline_notes") else "OK (no notes)")
                table_rows.append(
                    [
                        s["sample_id"][:36],
                        (s.get("project") or "-")[:16],
                        idx_pair,
                        f"{s['reads_m']:.2f}",
                        req,
                        rat,
                        perf,
                        q30,
                        note[:28],
                    ]
                )
            if table_rows:
                row_h = min(0.84, 0.025 * (len(table_rows) + 1) + 0.03)
                tbl = ax.table(
                    cellText=table_rows,
                    colLabels=col_labels,
                    loc="upper center",
                    bbox=[0.01, 0.92 - row_h, 0.98, row_h],
                    colWidths=[0.26, 0.12, 0.16, 0.06, 0.06, 0.06, 0.06, 0.06, 0.16],
                )
                tbl.auto_set_font_size(False)
                tbl.set_fontsize(7.2)
                for (r_i, c_i), cell in tbl.get_celld().items():
                    cell.set_edgecolor("#cbd5e0")
                    if r_i == 0:
                        cell.set_facecolor("#1a365d")
                        cell.set_text_props(color="white", fontweight="bold")
                    else:
                        cell.set_facecolor("#f7fafc" if r_i % 2 == 0 else "white")
                        cell.set_text_props(ha="left" if c_i in (0, 1, 2, 8) else "right")
            pdf.savefig(fig, bbox_inches="tight")
            plt.close(fig)

    return output_pdf


def generate_demux_qc(
    demux_dir: Path,
    *,
    bcl_dir: Path | None = None,
    pooling_sheet: Path | None = None,
) -> dict[str, Any]:
    """Parse Reports/* + SampleSheet + optional pooling targets and emit qc/{summary.json,*.html,*.pdf}."""
    d = Path(demux_dir).resolve()
    reports_dir = d / "Reports"
    stats_path = reports_dir / "Demultiplex_Stats.csv"
    if not stats_path.is_file():
        raise FileNotFoundError(f"Demultiplex_Stats.csv not found in {reports_dir}")

    # Resolve parent BCL dir automatically if demux_dir is <bcl_dir>/demux*
    eff_bcl = Path(bcl_dir).resolve() if bcl_dir is not None else d.parent
    bcl_meta: BclRunMetadata | None = None
    if (eff_bcl / "RunInfo.xml").is_file():
        try:
            bcl_meta = inspect_bcl_dir(eff_bcl)
        except Exception:
            bcl_meta = None

    # Load SampleSheet.csv + optional gsheet_pooling_sheet.csv for requested reads & PhiX %
    sheet_map: dict[str, dict[str, Any]] = {}
    expected_phix_pct: float | None = None

    for cand in (d / "SampleSheet.csv", pooling_sheet or (d / "gsheet_pooling_sheet.csv")):
        if cand is None or not Path(cand).is_file():
            continue
        try:
            parsed: ParsedPoolingSheet = parse_sample_sheet(Path(cand))
        except Exception:
            continue
        if parsed.expected_phix_pct is not None:
            expected_phix_pct = parsed.expected_phix_pct
        for row in parsed.samples:
            cur = sheet_map.setdefault(row.sample_id, {})
            if row.sample_project and not cur.get("project"):
                cur["project"] = row.sample_project
            if row.pipeline_notes and not cur.get("pipeline_notes"):
                cur["pipeline_notes"] = row.pipeline_notes
            if row.requested_reads_m is not None and cur.get("requested_reads_m") is None:
                cur["requested_reads_m"] = row.requested_reads_m
            if row.pool_pct is not None and cur.get("pool_pct") is None:
                cur["pool_pct"] = row.pool_pct
            if row.index and not cur.get("index"):
                cur["index"] = row.index
            if row.index2 and not cur.get("index2"):
                cur["index2"] = row.index2

    qmetrics = _parse_quality_metrics(reports_dir / "Quality_Metrics.csv")
    top_unk = _parse_top_unknown(reports_dir / "Top_Unknown_Barcodes.csv")
    hopped_reads, hop_total = _parse_index_hopping(reports_dir / "Index_Hopping_Counts.csv")

    # Aggregate Demultiplex_Stats.csv across lanes per SampleID
    agg: dict[str, dict[str, Any]] = {}
    undetermined_reads = 0
    with stats_path.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            sid = (row.get("SampleID") or row.get("Sample_ID") or "").strip()
            reads = _to_int(row.get("# Reads") or row.get("Reads"))
            perf = _to_int(row.get("# Perfect Index Reads"))
            one_mm = _to_int(row.get("# One Mismatch Index Reads"))
            idx_raw = (row.get("Index") or row.get("index") or "").strip()
            if sid.lower() == "undetermined":
                undetermined_reads += reads
                continue
            if not sid:
                continue
            cur = agg.setdefault(
                sid,
                {"reads": 0, "perfect": 0, "one_mm": 0, "index_str": idx_raw},
            )
            cur["reads"] += reads
            cur["perfect"] += perf
            cur["one_mm"] += one_mm

    demuxed_reads = sum(v["reads"] for v in agg.values())
    total_pf = demuxed_reads + undetermined_reads
    demux_pct = round((100.0 * demuxed_reads / total_pf) if total_pf > 0 else 0.0, 2)
    undet_pct = round((100.0 * undetermined_reads / total_pf) if total_pf > 0 else 0.0, 2)

    samples_out: list[dict[str, Any]] = []
    run_warnings: list[str] = []
    proj_agg: dict[str, dict[str, Any]] = {}

    # Preserve sheet order first, then any extra samples from Demultiplex_Stats
    ordered_sids = list(sheet_map.keys()) + [s for s in agg.keys() if s not in sheet_map]
    total_yield_bp = 0.0
    weighted_q30_num = 0.0
    weighted_mq_num = 0.0

    for sid in ordered_sids:
        st = agg.get(sid, {"reads": 0, "perfect": 0, "one_mm": 0, "index_str": ""})
        sm = sheet_map.get(sid, {})
        reads = int(st["reads"])
        reads_m = round(reads / 1e6, 3)
        pct_pf = round((100.0 * reads / total_pf) if total_pf > 0 else 0.0, 2)
        pct_perf = round((100.0 * st["perfect"] / reads), 2) if reads > 0 and st["perfect"] > 0 else None

        idx1 = sm.get("index") or (st["index_str"].split("-")[0] if st["index_str"] else "")
        idx2 = sm.get("index2") or (st["index_str"].split("-")[1] if "-" in st["index_str"] else "")
        req_m = sm.get("requested_reads_m")
        ratio = round(reads_m / req_m, 3) if (req_m is not None and req_m > 0) else None

        qm = qmetrics.get(sid)
        q30_pct = qm["q30_pct"] if qm else None
        mean_q = qm["mean_q"] if qm else None
        if qm and qm["yield_bp"] > 0:
            total_yield_bp += qm["yield_bp"]
            weighted_q30_num += qm["yield_bp"] * qm["q30_pct"]
            weighted_mq_num += qm["yield_bp"] * qm["mean_q"]

        swarns: list[str] = []
        if reads == 0:
            swarns.append("0 reads")
        elif ratio is not None and ratio < 0.5:
            swarns.append(f"under-represented ({ratio:.2f}x req)")
        elif ratio is not None and ratio > 2.5:
            swarns.append(f"over-represented ({ratio:.2f}x req)")
        if q30_pct is not None and q30_pct < 85.0:
            swarns.append(f"low Q30 ({q30_pct:.1f}%)")

        proj = sm.get("project") or "Unassigned"
        p_rec = proj_agg.setdefault(
            proj,
            {"project": proj, "n_samples": 0, "total_reads_m": 0.0, "requested_reads_m": 0.0, "n_warn": 0},
        )
        p_rec["n_samples"] += 1
        p_rec["total_reads_m"] = round(p_rec["total_reads_m"] + reads_m, 3)
        if req_m is not None:
            p_rec["requested_reads_m"] = round(p_rec["requested_reads_m"] + req_m, 3)
        if swarns:
            p_rec["n_warn"] += 1

        samples_out.append(
            {
                "sample_id": sid,
                "project": proj,
                "index": idx1,
                "index2": idx2,
                "reads": reads,
                "reads_m": reads_m,
                "pct_of_pf": pct_pf,
                "pct_perfect_index": pct_perf,
                "q30_pct": q30_pct,
                "mean_q": mean_q,
                "requested_reads_m": req_m,
                "actual_to_requested": ratio,
                "has_pipeline_notes": bool(sm.get("pipeline_notes")),
                "warnings": swarns,
            }
        )

    n_zero = sum(1 for s in samples_out if s["reads"] == 0)
    run_q30 = round(weighted_q30_num / total_yield_bp, 2) if total_yield_bp > 0 else None
    run_mq = round(weighted_mq_num / total_yield_bp, 2) if total_yield_bp > 0 else None
    hop_pct = round(100.0 * hopped_reads / hop_total, 3) if hop_total > 0 else None

    if n_zero > 0:
        run_warnings.append(f"{n_zero} sample(s) yielded 0 reads.")
    if expected_phix_pct is not None and undet_pct > expected_phix_pct + 10.0:
        run_warnings.append(
            f"Undetermined ({undet_pct:.1f}%) exceeds expected PhiX ({expected_phix_pct:.1f}%) by >10 percentage points."
        )
    elif expected_phix_pct is None and undet_pct > 25.0:
        run_warnings.append(f"High Undetermined rate ({undet_pct:.1f}%).")
    if top_unk and total_pf > 0 and (100.0 * top_unk[0]["reads"] / total_pf) >= 2.0:
        top_p = 100.0 * top_unk[0]["reads"] / total_pf
        run_warnings.append(
            f"Top unknown barcode {top_unk[0]['barcode']} accounts for {top_p:.1f}% of PF reads — check for missing or flipped index."
        )
    if hop_pct is not None and hop_pct > 1.5:
        run_warnings.append(f"Elevated index hopping ({hop_pct:.2f}%).")

    run_id = bcl_meta.run_id if bcl_meta is not None else d.parent.name
    summary: dict[str, Any] = {
        "schema_version": 1,
        "run_id": run_id,
        "run_date": bcl_meta.run_date if bcl_meta is not None else "",
        "instrument_id": bcl_meta.instrument_id if bcl_meta is not None else "",
        "instrument_type": bcl_meta.instrument_type if bcl_meta is not None else "",
        "flowcell_id": bcl_meta.flowcell_id if bcl_meta is not None else "",
        "kit_name": bcl_meta.kit_name if bcl_meta is not None else "",
        "read_structure": bcl_meta.read_structure if bcl_meta is not None else "",
        "demux_dir": str(d),
        "total_pf_reads": total_pf,
        "demuxed_reads": demuxed_reads,
        "undetermined_reads": undetermined_reads,
        "demux_pct": demux_pct,
        "undetermined_pct": undet_pct,
        "expected_phix_pct": expected_phix_pct,
        "q30_pct": run_q30,
        "mean_q": run_mq,
        "index_hopping_pct": hop_pct,
        "n_samples": len(samples_out),
        "n_zero_read_samples": n_zero,
        "n_with_pipeline_notes": sum(1 for s in samples_out if s["has_pipeline_notes"]),
        "projects": sorted(proj_agg.values(), key=lambda x: x["total_reads_m"], reverse=True),
        "warnings": run_warnings,
        "samples": samples_out,
        "top_unknown_barcodes": top_unk[:15],
    }

    qc_dir = d / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    summary_path = qc_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    plots = _build_plots(summary)
    html_path = qc_dir / "demux_qc_report.html"
    html_path.write_text(_render_html_report(summary, plots), encoding="utf-8")

    pdf_path = qc_dir / "demux_qc_summary.pdf"
    build_demux_qc_pdf(summary, plots, pdf_path)

    return {
        "summary": summary,
        "summary_json": str(summary_path),
        "qc_report_html": str(html_path),
        "qc_summary_pdf": str(pdf_path),
    }
