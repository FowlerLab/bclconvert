"""Click CLI entrypoint for bclconvert."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import click

from bclconvert import __version__
from bclconvert.bcl_meta import inspect_bcl_dir
from bclconvert.ingest import cleanup_ingest_source, ingest_bcl_run
from bclconvert.probe import run_bcl_probe
from bclconvert.provenance import build_run_catalog, verify_demux, write_demux_provenance
from bclconvert.qc import generate_demux_qc
from bclconvert.runner import (
    archive_pooling_sheet,
    detect_bcl_convert_version,
    lock_demux_outputs,
    run_bcl_convert,
)
from bclconvert.sge import DEFAULT_BCLCONVERT_MODULE, write_ingest_sge_script, write_sge_scripts
from bclconvert.sheet import (
    parse_sample_sheet,
    validate_and_prepare_sheet,
    write_bclconvert_samplesheet,
)
from bclconvert.slack import (
    DEFAULT_CHANNEL,
    post_demux_slack,
    resolve_slack_channel,
    resolve_slack_token,
    slack_setup_instructions,
)


@click.group()
@click.version_option(version=__version__)
def main() -> None:
    """bclconvert: Fowler Lab Illumina BCL -> validated demultiplexed FASTQ pipeline."""


@main.command("inspect-bcl")
@click.argument("bcl_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
def cmd_inspect_bcl(bcl_dir: Path) -> None:
    """Inspect RunInfo.xml & RunParameters.xml in an Illumina BCL run directory."""
    meta = inspect_bcl_dir(bcl_dir)
    out = meta.to_dict()
    out["bcl_convert_on_path"] = detect_bcl_convert_version()
    click.echo(json.dumps(out, indent=2))


@main.command("ingest")
@click.argument("source_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--dest-root", type=click.Path(path_type=Path), required=True, help="Target Illumina root (e.g. /net/fowler/vol1/shared/raw_data/illumina).")
@click.option("--run-name", type=str, default=None, help="Override destination folder name (default: native source folder name).")
@click.option("--threads", type=int, default=4, show_default=True, help="Parallel SHA-256 verification threads.")
@click.option("--allow-incomplete", is_flag=True, help="Allow ingest even if RTAComplete.txt or CopyComplete.txt is missing.")
@click.option("--verify-only", is_flag=True, help="Skip copying; independently SHA-256 verify existing destination against source.")
@click.option("--force", is_flag=True, help="Re-sync even if a verified ingest_manifest.json already exists.")
@click.option("--no-rsync", is_flag=True, help="Use pure-Python copy fallback instead of rsync.")
@click.option("--operator", type=str, default=None, help="Operator name/handle.")
def cmd_ingest(
    source_dir: Path,
    dest_root: Path,
    run_name: str | None,
    threads: int,
    allow_incomplete: bool,
    verify_only: bool,
    force: bool,
    no_rsync: bool,
    operator: str | None,
) -> None:
    """Copy a raw Illumina run from an instrument drop dir into raw_data/illumina/ and SHA-256 verify every file."""
    res = ingest_bcl_run(
        source_dir,
        dest_root,
        run_name=run_name,
        threads=threads,
        allow_incomplete=allow_incomplete,
        verify_only=verify_only,
        force=force,
        use_rsync=not no_rsync,
        operator=operator,
    )
    click.echo(json.dumps(res, indent=2))


@main.command("ingest-sge")
@click.argument("source_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--dest-root", type=click.Path(path_type=Path), required=True, help="Target raw_data/illumina root.")
@click.option("--sge-dir", type=click.Path(path_type=Path), required=True, help="Directory to write 00_ingest.sge & submit_ingest.sh.")
@click.option("--run-name", type=str, default=None)
@click.option("--operator", type=str, default=None)
@click.option("--cpus", type=int, default=4, show_default=True)
@click.option("--mem-per-slot", type=str, default="4G", show_default=True)
@click.option("--h-rt", type=str, default="04:00:00", show_default=True)
@click.option("--allow-incomplete", is_flag=True)
@click.option("--project", type=str, default=None)
@click.option("--cli-bin", type=str, default=None)
def cmd_ingest_sge(
    source_dir: Path,
    dest_root: Path,
    sge_dir: Path,
    run_name: str | None,
    operator: str | None,
    cpus: int,
    mem_per_slot: str,
    h_rt: str,
    allow_incomplete: bool,
    project: str | None,
    cli_bin: str | None,
) -> None:
    """Generate UW GS SGE script (00_ingest.sge) to copy + SHA-256 verify raw BCLs on a compute node."""
    scripts = write_ingest_sge_script(
        source_dir=source_dir,
        dest_root=dest_root,
        output_dir=sge_dir,
        run_name=run_name,
        operator=operator,
        cpus=cpus,
        mem_per_slot=mem_per_slot,
        h_rt=h_rt,
        allow_incomplete=allow_incomplete,
        project=project,
        cli_bin=cli_bin,
    )
    click.echo(json.dumps({k: str(v) for k, v in scripts.items()}, indent=2))


@main.command("cleanup-source")
@click.argument("run_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--demux-dir", type=click.Path(file_okay=False, path_type=Path), default=None, help="Demux directory to verify (default: <run_dir>/demux).")
@click.option("--allow-zero-reads", is_flag=True, help="Allow 0-read samples during demux verification gate.")
@click.option("--confirm-delete", is_flag=True, help="Actually delete the verified instrument drop folder (default is dry-run preview).")
def cmd_cleanup_source(
    run_dir: Path,
    demux_dir: Path | None,
    allow_zero_reads: bool,
    confirm_delete: bool,
) -> None:
    """Preview or delete the original instrument drop folder ONLY after ingest SHA-256 and demux verify pass."""
    res = cleanup_ingest_source(
        run_dir,
        demux_dir=demux_dir,
        allow_zero_reads=allow_zero_reads,
        execute=confirm_delete,
    )
    click.echo(json.dumps(res, indent=2))
    if not res["eligible"]:
        sys.exit(1)


@main.command("convert-sheet")
@click.argument("raw_sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-o", "--output", "output_path", type=click.Path(path_type=Path), required=True, help="Output strict bcl-convert v2 SampleSheet.csv.")
@click.option("--bcl-dir", type=click.Path(exists=True, file_okay=False, path_type=Path), default=None, help="Optional BCL directory for RunInfo.xml OverrideCycles & orientation checks.")
@click.option("--run-name", type=str, default=None, help="Override [Header] RunName.")
@click.option("--software-version", type=str, default="4.4.6", show_default=True, help="[BCLConvert_Settings] SoftwareVersion.")
@click.option("--mismatches-i1", type=int, default=1, show_default=True, help="BarcodeMismatchesIndex1.")
@click.option("--mismatches-i2", type=int, default=1, show_default=True, help="BarcodeMismatchesIndex2.")
@click.option("--auto-adjust-mismatches", is_flag=True, help="Tighten mismatch tolerance to 0 if collision risk detected.")
@click.option("--revcomp-index1", is_flag=True, help="Reverse-complement all i7 Index sequences.")
@click.option("--revcomp-index2", is_flag=True, help="Reverse-complement all i5 Index2 sequences (useful when converting legacy bcl2fastq NextSeq sheets).")
@click.option("--revcomp-i5-project", "revcomp_i5_projects", multiple=True, help="Reverse-complement Index2 only for specific Sample_Project / Index_Primer_Set group(s).")
@click.option("--lane-splitting", is_flag=True, help="Disable NoLaneSplitting (split output FASTQs per lane).")
@click.option("--create-index-fastqs", is_flag=True, help="Set CreateFastqForIndexReads=1.")
@click.option("--no-custom-columns", is_flag=True, help="Omit custom_* metadata columns (needed only for bcl-convert < 4.1).")
@click.option("--adapter-r1", type=str, default=None, help="Optional AdapterRead1 sequence.")
@click.option("--adapter-r2", type=str, default=None, help="Optional AdapterRead2 sequence.")
@click.option("--report-json", type=click.Path(path_type=Path), default=None, help="Write conversion & validation JSON report.")
def cmd_convert_sheet(
    raw_sheet: Path,
    output_path: Path,
    bcl_dir: Path | None,
    run_name: str | None,
    software_version: str,
    mismatches_i1: int,
    mismatches_i2: int,
    auto_adjust_mismatches: bool,
    revcomp_index1: bool,
    revcomp_index2: bool,
    revcomp_i5_projects: tuple[str, ...],
    lane_splitting: bool,
    create_index_fastqs: bool,
    no_custom_columns: bool,
    adapter_r1: str | None,
    adapter_r2: str | None,
    report_json: Path | None,
) -> None:
    """Convert a Fowler Lab Google Sheet / bcl2fastq v1 sheet into a validated bcl-convert v2 SampleSheet.csv."""
    meta = inspect_bcl_dir(bcl_dir) if bcl_dir is not None else None
    parsed = parse_sample_sheet(
        raw_sheet,
        revcomp_index1=revcomp_index1,
        revcomp_index2=revcomp_index2,
        revcomp_i5_projects=set(revcomp_i5_projects) if revcomp_i5_projects else None,
    )
    report = validate_and_prepare_sheet(
        parsed,
        bcl_meta=meta,
        mismatches_i1=mismatches_i1,
        mismatches_i2=mismatches_i2,
        auto_adjust_mismatches=auto_adjust_mismatches,
    )

    payload = report.to_dict()
    payload["source_format"] = parsed.source_format
    payload["expected_phix_pct"] = parsed.expected_phix_pct
    payload["skipped_rows"] = parsed.skipped_rows

    if report.ok:
        write_bclconvert_samplesheet(
            parsed,
            report,
            output_path,
            bcl_meta=meta,
            run_name=run_name,
            software_version=software_version,
            no_lane_splitting=not lane_splitting,
            create_fastq_for_index_reads=create_index_fastqs,
            include_custom_columns=not no_custom_columns,
            adapter_read1=adapter_r1,
            adapter_read2=adapter_r2,
        )
        payload["output_sheet"] = str(output_path.resolve())

    if report_json is not None:
        report_json.parent.mkdir(parents=True, exist_ok=True)
        report_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    click.echo(json.dumps(payload, indent=2))
    if not report.ok:
        sys.exit(1)


@main.command("probe")
@click.argument("bcl_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--sheet", "sample_sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True, help="bcl-convert v2 SampleSheet.csv to test.")
@click.option("--tile", type=str, default=None, help="Explicit tile regex (default: first tile from RunInfo.xml).")
@click.option("--bcl-convert-bin", type=str, default="bcl-convert", show_default=True)
@click.option("--threads", type=int, default=2, show_default=True)
@click.option("--keep-tmp-dir", type=click.Path(path_type=Path), default=None, help="Keep probe output directory for inspection.")
@click.option("--json-out", type=click.Path(path_type=Path), default=None, help="Write ProbeResult JSON to path.")
def cmd_probe(
    bcl_dir: Path,
    sample_sheet: Path,
    tile: str | None,
    bcl_convert_bin: str,
    threads: int,
    keep_tmp_dir: Path | None,
    json_out: Path | None,
) -> None:
    """Run a fast 1-tile bcl-convert dry test to empirically verify i7/i5 orientation & demux yield."""
    res = run_bcl_probe(
        bcl_dir,
        sample_sheet,
        tile=tile,
        bcl_convert_bin=bcl_convert_bin,
        threads=threads,
        keep_tmp_dir=keep_tmp_dir,
    )
    txt = json.dumps(res.to_dict(), indent=2)
    if json_out is not None:
        json_out.parent.mkdir(parents=True, exist_ok=True)
        json_out.write_text(txt + "\n", encoding="utf-8")
    click.echo(txt)
    if res.status.startswith("FAIL"):
        sys.exit(2)


@main.command("sge-script")
@click.argument("bcl_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--sheet", "sample_sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True, help="Validated bcl-convert v2 SampleSheet.csv.")
@click.option("--out-dir", "demux_dir", type=click.Path(path_type=Path), default=None, help="Target demux directory (default: <bcl_dir>/demux).")
@click.option("--sge-dir", type=click.Path(path_type=Path), default=None, help="Directory for SGE scripts (default: <out-dir>/sge_jobs).")
@click.option("--pooling-sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None, help="Original Google Sheet CSV export to archive & use for Requested Reads QC.")
@click.option("--illumina-root", type=click.Path(path_type=Path), default=None, help="Root raw_data/illumina directory to refresh runs.tsv/runs.html after demux.")
@click.option("--operator", type=str, default=None, help="Run operator name/handle.")
@click.option("--sheet-source", type=str, default=None, help="Source Google Sheet tab name or URL.")
@click.option("--module", "bcl_convert_module", type=str, default=DEFAULT_BCLCONVERT_MODULE, show_default=True)
@click.option("--cpus", type=int, default=8, show_default=True)
@click.option("--mem-per-slot", type=str, default="4G", show_default=True)
@click.option("--h-rt", type=str, default="04:00:00", show_default=True)
@click.option("--job-prefix", type=str, default="bclconv", show_default=True)
@click.option("--project", type=str, default=None, help="Optional SGE -P project.")
@click.option("--no-lock", is_flag=True, help="Do not chmod a-w outputs after demux.")
@click.option("--cli-bin", type=str, default=None, help="Explicit path to bclconvert CLI binary on cluster.")
def cmd_sge_script(
    bcl_dir: Path,
    sample_sheet: Path,
    demux_dir: Path | None,
    sge_dir: Path | None,
    pooling_sheet: Path | None,
    illumina_root: Path | None,
    operator: str | None,
    sheet_source: str | None,
    bcl_convert_module: str,
    cpus: int,
    mem_per_slot: str,
    h_rt: str,
    job_prefix: str,
    project: str | None,
    no_lock: bool,
    cli_bin: str | None,
) -> None:
    """Generate UW GS SGE scripts (00_probe.sge, 01_bclconvert.sge, submit.sh) using bcl-convert/4.4.6."""
    eff_demux = demux_dir if demux_dir is not None else (bcl_dir / "demux")
    scripts = write_sge_scripts(
        bcl_dir=bcl_dir,
        sample_sheet=sample_sheet,
        demux_dir=eff_demux,
        output_dir=sge_dir,
        pooling_sheet=pooling_sheet,
        illumina_root=illumina_root,
        operator=operator,
        sheet_source=sheet_source,
        bcl_convert_module=bcl_convert_module,
        cpus=cpus,
        mem_per_slot=mem_per_slot,
        h_rt=h_rt,
        job_prefix=job_prefix,
        project=project,
        lock_outputs=not no_lock,
        cli_bin=cli_bin,
    )
    click.echo(json.dumps({k: str(v) for k, v in scripts.items()}, indent=2))


@main.command("run")
@click.argument("bcl_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--sheet", "sample_sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), required=True)
@click.option("--out-dir", "demux_dir", type=click.Path(path_type=Path), default=None, help="Target demux directory (default: <bcl_dir>/demux).")
@click.option("--pooling-sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
@click.option("--bcl-convert-bin", type=str, default="bcl-convert", show_default=True)
@click.option("--threads", type=int, default=8, show_default=True)
@click.option("--operator", type=str, default=None)
@click.option("--sheet-source", type=str, default="")
@click.option("--status", type=click.Choice(["active", "canonical", "superseded", "test"]), default="active", show_default=True)
@click.option("--notes", type=str, default="")
@click.option("--no-strict-mode", is_flag=True)
@click.option("--force", is_flag=True, help="Allow writing into a non-empty demux directory.")
@click.option("--lock", "lock_outputs", is_flag=True, help="Lock FASTQs, SampleSheet.csv, and Reports read-only (0444) after QC.")
def cmd_run(
    bcl_dir: Path,
    sample_sheet: Path,
    demux_dir: Path | None,
    pooling_sheet: Path | None,
    bcl_convert_bin: str,
    threads: int,
    operator: str | None,
    sheet_source: str,
    status: str,
    notes: str,
    no_strict_mode: bool,
    force: bool,
    lock_outputs: bool,
) -> None:
    """Execute bcl-convert demultiplexing, isolate Undetermined, generate QC, and write provenance.json."""
    eff_demux = (demux_dir if demux_dir is not None else (bcl_dir / "demux")).resolve()
    meta = inspect_bcl_dir(bcl_dir)

    res = run_bcl_convert(
        bcl_dir,
        sample_sheet,
        eff_demux,
        bcl_convert_bin=bcl_convert_bin,
        threads=threads,
        strict_mode=not no_strict_mode,
        force=force,
    )
    if pooling_sheet is not None:
        archive_pooling_sheet(pooling_sheet, eff_demux)

    qc_res = generate_demux_qc(eff_demux, bcl_dir=bcl_dir, pooling_sheet=pooling_sheet)
    prov_path = write_demux_provenance(
        eff_demux,
        bcl_meta=meta,
        qc_summary=qc_res["summary"],
        bcl_convert_version=res["bcl_convert_version"],
        bcl_convert_bin=res["bcl_convert_bin"],
        command=res["command"],
        operator=operator,
        status=status,
        sheet_source=sheet_source,
        notes=notes,
    )
    n_locked = lock_demux_outputs(eff_demux) if lock_outputs else 0

    out = {
        "run_id": res["run_id"],
        "demux_dir": str(eff_demux),
        "bcl_convert_version": res["bcl_convert_version"],
        "provenance_json": str(prov_path),
        "qc_report_html": qc_res["qc_report_html"],
        "qc_summary_pdf": qc_res["qc_summary_pdf"],
        "locked_files": n_locked,
        "demux_pct": qc_res["summary"]["demux_pct"],
        "undetermined_pct": qc_res["summary"]["undetermined_pct"],
        "warnings": qc_res["summary"]["warnings"],
    }
    click.echo(json.dumps(out, indent=2))


@main.command("qc")
@click.argument("demux_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--bcl-dir", type=click.Path(exists=True, file_okay=False, path_type=Path), default=None)
@click.option("--pooling-sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
def cmd_qc(demux_dir: Path, bcl_dir: Path | None, pooling_sheet: Path | None) -> None:
    """(Re)generate qc/summary.json, qc/demux_qc_report.html, and qc/demux_qc_summary.pdf from Reports/*."""
    res = generate_demux_qc(demux_dir, bcl_dir=bcl_dir, pooling_sheet=pooling_sheet)
    click.echo(
        json.dumps(
            {
                "run_id": res["summary"]["run_id"],
                "summary_json": res["summary_json"],
                "qc_report_html": res["qc_report_html"],
                "qc_summary_pdf": res["qc_summary_pdf"],
                "demux_pct": res["summary"]["demux_pct"],
                "undetermined_pct": res["summary"]["undetermined_pct"],
                "warnings": res["summary"]["warnings"],
            },
            indent=2,
        )
    )


@main.command("verify")
@click.argument("demux_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--strict", is_flag=True, help="Exit non-zero on any warnings as well as errors.")
@click.option("--allow-zero-reads", is_flag=True, help="Treat 0-read samples as warnings instead of errors.")
def cmd_verify(demux_dir: Path, strict: bool, allow_zero_reads: bool) -> None:
    """Verify FASTQ integrity, gzip headers, SampleSheet SHA-256, and QC outputs."""
    res = verify_demux(demux_dir, allow_zero_reads=allow_zero_reads)
    click.echo(json.dumps(res, indent=2))
    if not res["ok"] or (strict and res["warnings"]):
        sys.exit(1)


@main.command("catalog")
@click.argument("illumina_root", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--output-dir", type=click.Path(path_type=Path), default=None, help="Where to write runs.tsv and runs.html (default: illumina_root).")
def cmd_catalog(illumina_root: Path, output_dir: Path | None) -> None:
    """Rebuild the primary record runs.tsv & searchable runs.html across all demuxed runs."""
    res = build_run_catalog(illumina_root, output_dir=output_dir)
    click.echo(json.dumps(res, indent=2))


@main.command("notify-slack")
@click.argument("demux_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--channel", type=str, default=None, help=f"Slack channel ID or name (default: {DEFAULT_CHANNEL}).")
@click.option("--token", type=str, default=None, help="Explicit Slack bot token (xoxb-...).")
@click.option("--cluster-path", type=str, default=None, help="Cluster path to display when posting from a local staged copy.")
@click.option("--catalog-path", type=str, default="/net/fowler/vol1/shared/raw_data/illumina/runs.html", show_default=True)
@click.option("--no-qc-pdf", is_flag=True, help="Do not attach qc/demux_qc_summary.pdf.")
@click.option("--attach", "extra_attachments", multiple=True, type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--no-channel-mention", is_flag=True, help="Do not prefix the message with @channel (<!channel>).")
@click.option("--send", is_flag=True, help="Actually post to Slack (default is dry-run preview).")
def cmd_notify_slack(
    demux_dir: Path,
    channel: str | None,
    token: str | None,
    cluster_path: str | None,
    catalog_path: str | None,
    no_qc_pdf: bool,
    extra_attachments: tuple[Path, ...],
    no_channel_mention: bool,
    send: bool,
) -> None:
    """Preview (dry-run) or post demux summary + native QC PDF to #ngs_sequencing."""
    eff_channel = resolve_slack_channel(channel)
    eff_token = resolve_slack_token(token)

    if send and not eff_token:
        click.echo(slack_setup_instructions(eff_channel), err=True)
        sys.exit(1)

    res = post_demux_slack(
        demux_dir,
        token=eff_token or "DRY_RUN",
        channel=eff_channel,
        cluster_demux_path=cluster_path,
        catalog_path=catalog_path,
        include_qc_pdf=not no_qc_pdf,
        extra_attachments=list(extra_attachments),
        mention_channel=not no_channel_mention,
        dry_run=not send,
    )
    click.echo(json.dumps(res, indent=2))
