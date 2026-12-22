"""Deterministic unit and end-to-end tests for bclconvert."""

from __future__ import annotations

import csv
import gzip
import json
import os
import stat
from pathlib import Path

import pytest
from click.testing import CliRunner

from bclconvert.bcl_meta import inspect_bcl_dir
from bclconvert.cli import main
from bclconvert.probe import analyze_probe_reports
from bclconvert.provenance import build_run_catalog, verify_demux
from bclconvert.qc import generate_demux_qc
from bclconvert.sge import write_sge_scripts
from bclconvert.sheet import (
    parse_sample_sheet,
    render_bclconvert_samplesheet,
    reverse_complement,
    sanitize_sample_id,
    validate_and_prepare_sheet,
)
from bclconvert.slack import build_demux_slack_message, post_demux_slack


def _make_mock_bcl_dir(
    root: Path,
    run_id: str = "261217_VH00123_45_AACDEFGM5",
    *,
    i7_cycles: int = 9,
    i5_cycles: int = 8,
    i5_rc: str = "Y",
    create_bcl: bool = True,
) -> Path:
    bcl = root / run_id
    bcl.mkdir(parents=True, exist_ok=True)
    (bcl / "RunInfo.xml").write_text(
        f"""<?xml version="1.0"?>
<RunInfo Version="6">
  <Run Id="{run_id}" Number="45">
    <Flowcell>AACDEFGM5</Flowcell>
    <Instrument>VH00123</Instrument>
    <Date>2026-12-17T10:00:00Z</Date>
    <Reads>
      <Read Number="1" NumCycles="25" IsIndexedRead="N"/>
      <Read Number="2" NumCycles="{i7_cycles}" IsIndexedRead="Y" IsReverseComplement="N"/>
      <Read Number="3" NumCycles="{i5_cycles}" IsIndexedRead="Y" IsReverseComplement="{i5_rc}"/>
      <Read Number="4" NumCycles="25" IsIndexedRead="N"/>
    </Reads>
    <FlowcellLayout LaneCount="1" SurfaceCount="2" SwathCount="3" TileCount="12">
      <TileSet TileNamingConvention="FiveDigit">
        <Tiles>
          <Tile>1_11101</Tile>
          <Tile>1_11102</Tile>
        </Tiles>
      </TileSet>
    </FlowcellLayout>
  </Run>
</RunInfo>
""",
        encoding="utf-8",
    )
    (bcl / "RunParameters.xml").write_text(
        """<?xml version="1.0"?>
<RunParameters>
  <InstrumentType>NextSeq 2000</InstrumentType>
  <FlowCellType>P4</FlowCellType>
  <ReagentKitName>P4 50</ReagentKitName>
</RunParameters>
""",
        encoding="utf-8",
    )
    (bcl / "RTAComplete.txt").write_text("done\n", encoding="utf-8")
    (bcl / "CopyComplete.txt").write_text("done\n", encoding="utf-8")
    (bcl / "InterOp").mkdir(exist_ok=True)
    if create_bcl:
        bc = bcl / "Data" / "Intensities" / "BaseCalls" / "L001" / "C1.1"
        bc.mkdir(parents=True, exist_ok=True)
        (bc / "L001_1.cbcl").write_bytes(b"CBCL")
    return bcl


def _write_messy_fowler_pooling_csv(path: Path) -> Path:
    """Create a realistic Fowler Lab pooling sheet with mixed 8bp/9bp indices, spaces, lowercase, PhiX, #DIV/0!."""
    rows = [
        ["", "", "", "", "", "", "", "", "", "", "RUN DATE", "12/17/2026", ""],
        ["", "", "", "", "", "", "", "", "", "", "AVAILABLE READS (M)", "1500", ""],
        ["", "", "", "", "", "", "", "", "", "", "CLAIMED READS (M)", "200", ""],
        ["", "", "", "", "", "", "", "", "", "", "", "", ""],
        [
            "Sample_ID",
            "Sample_Name",
            "Index_Plate_Well",
            "I7_Index_ID",
            "index1",
            "Index_Plate_Well",
            "I5_Index_ID",
            "index2",
            "Sample_Project",
            "Index_ID",
            "requested reads (M)",
            "% of pool",
            "pipeline_notes",
        ],
        [
            "RET SB2 gDNA TP4_Rep1 ",
            "RET SB2 gDNA TP4_Rep1 ",
            "",
            "RYC021",
            "GACTTCGTA",  # 9 bp!
            "",
            "RYC003",
            "TAGTTAGC",  # 8 bp
            "RET_SB2",
            "RYC",
            "45",
            "22.5%",
            "pipeline=growth; library=RET_SB2; assay=growth; condition=DMSO; timepoint=TP4; rep=1",
        ],
        ["", "", "", "", "", "", "", "", "", "", "#DIV/0!", "0.00%", ""],
        [
            "EGFR SB1 HSp90_ Flag 1 ",
            "EGFR SB1 HSp90_ Flag 1 ",
            "JJS9",
            "Labelseq",
            "CAGGATAA",  # 8 bp!
            "JJS16",
            "Labelseq",
            "GAGTCTGT",  # 8 bp
            "EGFR_SB1",
            "Labelseq",
            "50",
            "25.0%",
            "pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1",
        ],
        [
            "F8_MAVE2_anti-A2_Q1_Rep1",
            "F8_MAVE2_anti-A2_Q1_Rep1",
            "",
            "NP0551",
            "atgagtac",  # lowercase 8 bp
            "",
            "NP0567",
            "gttgttaa",  # lowercase 8 bp
            "F8_MAVE2",
            "F8",
            "50",
            "25.0%",
            "pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1",
        ],
        ["Phix (seqwell) ", "", "", "", "", "", "", "", "", "", "15", "7.50%", ""],
        # Stray unused primer row at bottom with no Sample_ID
        ["", "", "F6", "P7_index_46a", "CTTTCAAG", "F11", "P5_index_38a", "TCGTGTGG", "", "", "", "", ""],
    ]
    with path.open("w", encoding="utf-8", newline="") as fh:
        csv.writer(fh).writerows(rows)
    return path


def test_inspect_bcl_dir_parses_nextseq2000_metadata(tmp_path: Path) -> None:
    bcl = _make_mock_bcl_dir(tmp_path, i7_cycles=9, i5_cycles=8, i5_rc="Y")
    meta = inspect_bcl_dir(bcl)
    assert meta.run_id == "261217_VH00123_45_AACDEFGM5"
    assert meta.run_date == "2026-12-17"
    assert meta.instrument_type == "NextSeq 2000"
    assert "P4" in meta.kit_name
    assert meta.read_structure == "25-9-8-25"
    assert meta.i7_cycles == 9
    assert meta.i5_cycles == 8
    assert meta.i5_is_reverse_complement is True
    assert meta.is_two_channel is True
    assert meta.first_tile == "s_1_11101"
    assert meta.rta_complete is True
    assert meta.bcl_files_present is True


def test_messy_pooling_sheet_conversion_with_mixed_index_lengths(tmp_path: Path) -> None:
    bcl = _make_mock_bcl_dir(tmp_path, i7_cycles=9, i5_cycles=8, i5_rc="Y")
    meta = inspect_bcl_dir(bcl)
    raw_csv = _write_messy_fowler_pooling_csv(tmp_path / "gsheet.csv")

    parsed = parse_sample_sheet(raw_csv)
    assert parsed.source_format == "pooling_sheet"
    assert len(parsed.samples) == 3
    assert parsed.expected_phix_pct == pytest.approx(7.5)
    assert parsed.samples[0].sample_id == "RET_SB2_gDNA_TP4_Rep1"
    assert parsed.samples[1].sample_id == "EGFR_SB1_HSp90_Flag_1"
    assert parsed.samples[2].index == "ATGAGTAC"
    assert parsed.samples[2].index2 == "GTTGTTAA"
    assert len(parsed.renames) == 2

    report = validate_and_prepare_sheet(parsed, bcl_meta=meta)
    assert report.ok is True
    assert report.mixed_index_lengths is True
    assert report.uses_per_sample_override_cycles is True
    assert report.global_override_cycles is None
    assert parsed.samples[0].override_cycles == "Y25;I9;I8;Y25"
    assert parsed.samples[1].override_cycles == "Y25;I8N1;I8;Y25"
    assert parsed.samples[2].override_cycles == "Y25;I8N1;I8;Y25"

    v2_text = render_bclconvert_samplesheet(parsed, report, bcl_meta=meta)
    assert "[Header]" in v2_text
    assert "FileFormatVersion,2" in v2_text
    assert "[BCLConvert_Settings]" in v2_text
    assert "SoftwareVersion,4.4.6" in v2_text
    assert "NoLaneSplitting,true" in v2_text
    assert "FastqCompressionFormat,gzip" in v2_text
    # Must NOT have global OverrideCycles when using per-sample OverrideCycles
    settings_block = v2_text.split("[BCLConvert_Settings]")[1].split("[BCLConvert_Data]")[0]
    assert "OverrideCycles" not in settings_block
    data_block = v2_text.split("[BCLConvert_Data]")[1]
    assert "OverrideCycles" in data_block
    assert "custom_pipeline_notes" in data_block
    assert "Y25;I9;I8;Y25" in data_block
    assert "Y25;I8N1;I8;Y25" in data_block


def test_collision_and_dark_cycle_validation(tmp_path: Path) -> None:
    csv_path = tmp_path / "collide.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample_ID", "Index", "Index2"])
        w.writerow(["S1", "GGGGGGGG", "AAAAAAAA"])
        w.writerow(["S2", "GGGGGGGA", "AAAAAAAT"])  # dist (1, 1) collides under mismatches=(1,1)

    parsed = parse_sample_sheet(csv_path)
    rep_err = validate_and_prepare_sheet(parsed, mismatches_i1=1, mismatches_i2=1)
    assert rep_err.ok is False
    assert any("collision risk" in e.lower() for e in rep_err.errors)
    assert any("all-g" in w.lower() for w in rep_err.warnings)

    rep_auto = validate_and_prepare_sheet(
        parsed, mismatches_i1=1, mismatches_i2=1, auto_adjust_mismatches=True
    )
    assert rep_auto.ok is True
    assert rep_auto.barcode_mismatches_i1 == 0
    assert rep_auto.barcode_mismatches_i2 == 0


def test_probe_catches_nextseq2000_i5_double_revcomp(tmp_path: Path) -> None:
    """Simulate legacy bcl2fastq i5 revcomp on NextSeq 2000 (IsReverseComplement='Y') where bcl-convert misses reads."""
    raw_csv = _write_messy_fowler_pooling_csv(tmp_path / "gsheet.csv")
    parsed = parse_sample_sheet(raw_csv)
    # Sample 2 is F8_MAVE2 with Index=ATGAGTAC, Index2=GTTGTTAA (already revcomped in legacy sheet).
    # Physically on NextSeq 2000 (IsReverseComplement='Y'), the sequencer reads the forward i5 sequence
    # 'GTTGTTAA' in physical orientation -> Top_Unknown_Barcodes reports index2='GTTGTTAA'.
    # When analyze_probe_reports normalizes physical Top_Unknown_Barcodes via rc() (because IsReverseComplement='Y'),
    # it gets 'TTAACAAC' = rc('GTTGTTAA') -> matches sample 2 under `revcomp_i5`!
    reports = tmp_path / "Reports"
    reports.mkdir()
    with (reports / "Demultiplex_Stats.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Lane", "SampleID", "Index", "# Reads", "# Perfect Index Reads", "# One Mismatch Index Reads"])
        w.writerow(["1", "RET_SB2_gDNA_TP4_Rep1", "GACTTCGTA-TAGTTAGC", "20000", "19800", "200"])
        w.writerow(["1", "EGFR_SB1_HSp90_Flag_1", "CAGGATAA-GAGTCTGT", "25000", "24800", "200"])
        w.writerow(["1", "F8_MAVE2_anti-A2_Q1_Rep1", "ATGAGTAC-GTTGTTAA", "0", "0", "0"])
        w.writerow(["1", "Undetermined", "", "30000", "0", "0"])

    with (reports / "Top_Unknown_Barcodes.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Lane", "index", "index2", "# Reads", "% of Unknown Barcodes", "% of All Reads"])
        # Physical read has index1=ATGAGTACA (9bp, prefix ATGAGTAC) and physical index2=GTTGTTAA
        w.writerow(["1", "ATGAGTACA", "GTTGTTAA", "24000", "80.0", "32.0"])
        w.writerow(["1", "GGGGGGGGG", "GGGGGGGG", "6000", "20.0", "8.0"])

    res = analyze_probe_reports(reports, parsed.samples, tile="s_1_11101", i5_is_reverse_complement=True)
    assert res.status == "FAIL_ORIENTATION_FLIP"
    assert "F8_MAVE2" in res.recommended_revcomp_groups
    assert "--revcomp-index2" in res.recommended_action

    # After flipping only F8_MAVE2's index2, verify the converted sequence is TTAACAAC
    parsed_fixed = parse_sample_sheet(raw_csv, revcomp_i5_projects={"F8_MAVE2"})
    f8_row = next(s for s in parsed_fixed.samples if s.sample_project == "F8_MAVE2")
    assert f8_row.index2 == reverse_complement("GTTGTTAA") == "TTAACAAC"
    # Other projects remain untouched
    egfr_row = next(s for s in parsed_fixed.samples if s.sample_project == "EGFR_SB1")
    assert egfr_row.index2 == "GAGTCTGT"


def _make_fake_bcl_convert_binary(path: Path) -> Path:
    """Create a tiny executable stub simulating bcl-convert 4.4.6 outputs."""
    script = """#!/usr/bin/env python3
import csv, gzip, sys
from pathlib import Path

args = sys.argv[1:]
if "-V" in args or "--version" in args:
    print("bcl-convert Version 00.000.000.4.4.6")
    sys.exit(0)

out_dir = Path(args[args.index("--output-directory") + 1])
sheet_path = Path(args[args.index("--sample-sheet") + 1])
out_dir.mkdir(parents=True, exist_ok=True)
rep_dir = out_dir / "Reports"
rep_dir.mkdir(exist_ok=True)

# Parse Sample_ID rows after [BCLConvert_Data]
rows = list(csv.reader(sheet_path.open("r", encoding="utf-8")))
data_idx = next(i for i, r in enumerate(rows) if r and r[0].strip() == "[BCLConvert_Data]")
hdr = rows[data_idx + 1]
sid_i = hdr.index("Sample_ID")
i1_i = hdr.index("Index")
i2_i = hdr.index("Index2") if "Index2" in hdr else None
samples = [r for r in rows[data_idx + 2:] if r and r[sid_i].strip()]

stats_rows = [["Lane", "SampleID", "Index", "# Reads", "# Perfect Index Reads", "# One Mismatch Index Reads"]]
qm_rows = [["Lane", "SampleID", "index", "index2", "ReadNumber", "Yield", "YieldQ30", "Quality Score Sum", "Mean Quality Score (PF)", "% Q30"]]
for idx, r in enumerate(samples, start=1):
    sid = r[sid_i].strip()
    i1 = r[i1_i].strip()
    i2 = r[i2_i].strip() if i2_i is not None else ""
    for mate in ("R1", "R2"):
        fq = out_dir / f"{sid}_S{idx}_{mate}_001.fastq.gz"
        with gzip.open(fq, "wt", encoding="utf-8") as gz:
            gz.write(f"@{sid}_1\\nACGTACGTACGTACGTACGTACGTA\\n+\\nIIIIIIIIIIIIIIIIIIIIIIIII\\n")
    reads = 48_000_000 if idx != 3 else 18_000_000  # make sample 3 slightly under-represented
    stats_rows.append(["1", sid, f"{i1}-{i2}", str(reads), str(int(reads * 0.98)), str(int(reads * 0.02))])
    qm_rows.append(["1", sid, i1, i2, "1", str(reads * 25), str(int(reads * 25 * 0.94)), str(reads * 25 * 36), "36.0", "0.94"])

# Also write Undetermined FASTQs at top level so runner isolates them
for mate in ("R1", "R2"):
    with gzip.open(out_dir / f"Undetermined_S0_{mate}_001.fastq.gz", "wt", encoding="utf-8") as gz:
        gz.write("@undet\\nNNNNNNNNNNNNNNNNNNNNNNNNN\\n+\\n#########################\\n")
stats_rows.append(["1", "Undetermined", "", "10000000", "0", "0"])

with (rep_dir / "Demultiplex_Stats.csv").open("w", encoding="utf-8", newline="") as fh:
    csv.writer(fh).writerows(stats_rows)
with (rep_dir / "Quality_Metrics.csv").open("w", encoding="utf-8", newline="") as fh:
    csv.writer(fh).writerows(qm_rows)
with (rep_dir / "Top_Unknown_Barcodes.csv").open("w", encoding="utf-8", newline="") as fh:
    csv.writer(fh).writerows([
        ["Lane", "index", "index2", "# Reads", "% of Unknown Barcodes", "% of All Reads"],
        ["1", "GGGGGGGGG", "GGGGGGGG", "1500000", "15.0", "1.2"],
    ])
with (rep_dir / "Index_Hopping_Counts.csv").open("w", encoding="utf-8", newline="") as fh:
    csv.writer(fh).writerows([
        ["Lane", "SampleID", "index", "index2", "# Reads"],
        ["1", samples[0][sid_i], samples[0][i1_i], samples[0][i2_i], "48000000"],
        ["1", "", samples[0][i1_i], samples[1][i2_i], "200000"],
    ])
"""
    path.write_text(script, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


def test_end_to_end_cli_run_verify_catalog_and_slack_preview(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("MPLCONFIGDIR", str(tmp_path / "mpl"))
    illumina_root = tmp_path / "raw_data" / "illumina"
    bcl_dir = _make_mock_bcl_dir(illumina_root, i7_cycles=9, i5_cycles=8, i5_rc="Y")
    raw_csv = _write_messy_fowler_pooling_csv(tmp_path / "gsheet_1217.csv")
    v2_sheet = tmp_path / "SampleSheet.csv"
    fake_bin = _make_fake_bcl_convert_binary(tmp_path / "fake-bcl-convert")

    runner = CliRunner()

    # 1. convert-sheet
    r1 = runner.invoke(
        main,
        ["convert-sheet", str(raw_csv), "--bcl-dir", str(bcl_dir), "-o", str(v2_sheet)],
    )
    assert r1.exit_code == 0, r1.output
    assert v2_sheet.is_file()

    # 2. sge-script
    r_sge = runner.invoke(
        main,
        [
            "sge-script",
            str(bcl_dir),
            "--sheet",
            str(v2_sheet),
            "--pooling-sheet",
            str(raw_csv),
            "--illumina-root",
            str(illumina_root),
            "--operator",
            "dfowler",
        ],
    )
    assert r_sge.exit_code == 0, r_sge.output
    sge_files = json.loads(r_sge.output)
    demux_sge_txt = Path(sge_files["demux_script"]).read_text(encoding="utf-8")
    assert "module load bcl-convert/4.4.6" in demux_sge_txt
    assert "--lock" in demux_sge_txt

    # 3. run (using stub bcl-convert binary, outputting to default <bcl_dir>/demux)
    r_run = runner.invoke(
        main,
        [
            "run",
            str(bcl_dir),
            "--sheet",
            str(v2_sheet),
            "--pooling-sheet",
            str(raw_csv),
            "--bcl-convert-bin",
            str(fake_bin),
            "--operator",
            "dfowler",
            "--sheet-source",
            "12172026_p4_50",
            "--lock",
        ],
    )
    assert r_run.exit_code == 0, r_run.output
    demux_dir = bcl_dir / "demux"
    assert (demux_dir / "undetermined" / "Undetermined_S0_R1_001.fastq.gz").is_file()
    assert not (demux_dir / "Undetermined_S0_R1_001.fastq.gz").exists()
    assert (demux_dir / "qc" / "demux_qc_report.html").is_file()
    assert (demux_dir / "qc" / "demux_qc_summary.pdf").is_file()
    assert (demux_dir / "provenance.json").is_file()
    assert (demux_dir / "gsheet_pooling_sheet.csv").is_file()
    # Verify read-only lock was applied to SampleSheet.csv
    assert (os.stat(demux_dir / "SampleSheet.csv").st_mode & 0o222) == 0

    # 4. verify --strict
    r_ver = runner.invoke(main, ["verify", str(demux_dir), "--strict"])
    assert r_ver.exit_code == 0, r_ver.output
    ver_data = json.loads(r_ver.output)
    assert ver_data["ok"] is True
    assert ver_data["n_fastqs_checked"] == 6

    # 5. catalog (runs.tsv + runs.html)
    r_cat = runner.invoke(main, ["catalog", str(illumina_root)])
    assert r_cat.exit_code == 0, r_cat.output
    runs_tsv = illumina_root / "runs.tsv"
    runs_html = illumina_root / "runs.html"
    assert runs_tsv.is_file() and runs_html.is_file()
    tsv_text = runs_tsv.read_text(encoding="utf-8")
    assert "261217_VH00123_45_AACDEFGM5" in tsv_text
    assert "present" in tsv_text
    assert "4.4.6" in tsv_text

    # 6. notify-slack (dry-run preview)
    r_sl = runner.invoke(
        main,
        [
            "notify-slack",
            str(demux_dir),
            "--cluster-path",
            "/net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux",
        ],
    )
    assert r_sl.exit_code == 0, r_sl.output
    sl_data = json.loads(r_sl.output)
    assert sl_data["dry_run"] is True
    assert sl_data["message"].startswith("<!channel> ")
    assert "261217_VH00123_45_AACDEFGM5" in sl_data["message"]
    assert "seqtoscore import-sheet" in sl_data["message"]
    assert any(a.endswith("demux_qc_summary.pdf") for a in sl_data["attachments"])

    # Verify --no-channel-mention omits <!channel>
    r_sl_quiet = runner.invoke(main, ["notify-slack", str(demux_dir), "--no-channel-mention"])
    assert r_sl_quiet.exit_code == 0, r_sl_quiet.output
    assert "<!channel>" not in json.loads(r_sl_quiet.output)["message"]

    # Clean up read-only permissions so pytest tmp_path teardown succeeds cleanly
    for p in demux_dir.rglob("*"):
        if p.is_file():
            os.chmod(p, 0o644)


def test_ingest_sha256_verification_and_guarded_cleanup(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify instrument drop -> raw_data/illumina ingest, SHA-256 tamper detection, and cleanup-source gates."""
    monkeypatch.setenv("MPLCONFIGDIR", str(tmp_path / "mpl"))
    inst_root = tmp_path / "instrument" / "nextseq" / "3rdfl_phoenix2000"
    illumina_root = tmp_path / "shared" / "raw_data" / "illumina"
    src_run = _make_mock_bcl_dir(inst_root, run_id="261218_VH00123_46_AACDEFGM6", i7_cycles=9, i5_cycles=8)

    runner = CliRunner()

    # 1. Incomplete marker gates: missing RTAComplete.txt OR CopyComplete.txt must block ingest
    (src_run / "RTAComplete.txt").unlink()
    r_inc_rta = runner.invoke(main, ["ingest", str(src_run), "--dest-root", str(illumina_root)])
    assert r_inc_rta.exit_code != 0
    (src_run / "RTAComplete.txt").write_text("done\n", encoding="utf-8")

    (src_run / "CopyComplete.txt").unlink()
    r_inc_copy = runner.invoke(main, ["ingest", str(src_run), "--dest-root", str(illumina_root)])
    assert r_inc_copy.exit_code != 0
    (src_run / "CopyComplete.txt").write_text("done\n", encoding="utf-8")

    # Guardrail: refuse to overwrite ANY existing non-empty directory in raw_data without --force
    existing_dest = illumina_root / "261218_VH00123_46_AACDEFGM6"
    existing_dest.mkdir(parents=True, exist_ok=True)
    (existing_dest / "existing_file.txt").write_text("do not overwrite\n", encoding="utf-8")
    r_exists = runner.invoke(main, ["ingest", str(src_run), "--dest-root", str(illumina_root)])
    assert r_exists.exit_code != 0
    (existing_dest / "existing_file.txt").unlink()

    r_ing = runner.invoke(
        main,
        ["ingest", str(src_run), "--dest-root", str(illumina_root), "--threads", "2", "--operator", "dfowler"],
    )
    assert r_ing.exit_code == 0, r_ing.output
    ing_data = json.loads(r_ing.output)
    assert ing_data["verified"] is True
    assert ing_data["n_files"] == 5
    dst_run = illumina_root / "261218_VH00123_46_AACDEFGM6"
    assert (dst_run / "ingest_manifest.json").is_file()

    # 2. ingest-sge script generation
    r_isge = runner.invoke(
        main,
        [
            "ingest-sge",
            str(src_run),
            "--dest-root",
            str(illumina_root),
            "--sge-dir",
            str(tmp_path / "ingest_sge"),
            "--operator",
            "dfowler",
        ],
    )
    assert r_isge.exit_code == 0, r_isge.output
    isge_files = json.loads(r_isge.output)
    assert "ingest" in Path(isge_files["ingest_script"]).read_text(encoding="utf-8")

    # 3. Tamper detection: corrupting a copied CBCL fails --verify-only
    copied_cbcl = dst_run / "Data" / "Intensities" / "BaseCalls" / "L001" / "C1.1" / "L001_1.cbcl"
    copied_cbcl.write_bytes(b"CORRUPT")
    r_bad = runner.invoke(main, ["ingest", str(src_run), "--dest-root", str(illumina_root), "--verify-only"])
    assert r_bad.exit_code != 0
    # Re-sync with --force restores exact SHA-256 match
    r_fix = runner.invoke(main, ["ingest", str(src_run), "--dest-root", str(illumina_root), "--force"])
    assert r_fix.exit_code == 0, r_fix.output

    # 4. cleanup-source MUST refuse before demux is completed & verified
    r_pre = runner.invoke(main, ["cleanup-source", str(dst_run)])
    assert r_pre.exit_code != 0
    assert src_run.is_dir()

    # 5. Run demux on destination, verify provenance links ingest_manifest, then test cleanup-source preview & delete
    raw_csv = _write_messy_fowler_pooling_csv(tmp_path / "gsheet_1218.csv")
    v2_sheet = tmp_path / "SampleSheet_1218.csv"
    fake_bin = _make_fake_bcl_convert_binary(tmp_path / "fake-bcl-convert")
    assert runner.invoke(main, ["convert-sheet", str(raw_csv), "--bcl-dir", str(dst_run), "-o", str(v2_sheet)]).exit_code == 0
    r_demux = runner.invoke(
        main,
        ["run", str(dst_run), "--sheet", str(v2_sheet), "--bcl-convert-bin", str(fake_bin), "--operator", "dfowler"],
    )
    assert r_demux.exit_code == 0, r_demux.output
    prov = json.loads((dst_run / "demux" / "provenance.json").read_text(encoding="utf-8"))
    assert prov["inputs"]["ingest_manifest"]["verified"] is True
    assert prov["inputs"]["ingest_manifest"]["source_dir"] == str(src_run.resolve())

    # Dry-run preview passes eligibility and does NOT delete source
    r_dry = runner.invoke(main, ["cleanup-source", str(dst_run)])
    assert r_dry.exit_code == 0, r_dry.output
    dry_data = json.loads(r_dry.output)
    assert dry_data["eligible"] is True
    assert dry_data["dry_run"] is True
    assert dry_data["deleted"] is False
    assert src_run.is_dir()

    # Confirmed delete removes instrument drop & stamps ingest_manifest.json
    r_del = runner.invoke(main, ["cleanup-source", str(dst_run), "--confirm-delete"])
    assert r_del.exit_code == 0, r_del.output
    del_data = json.loads(r_del.output)
    assert del_data["deleted"] is True
    assert not src_run.exists()
    updated_manifest = json.loads((dst_run / "ingest_manifest.json").read_text(encoding="utf-8"))
    assert updated_manifest["source_cleaned_at"] is not None


def test_split_seqtoscore_columns_and_roundtrip(tmp_path: Path) -> None:
    """Verify split Assay/Library/Condition/Channel_Bin/Rep/Extra_Notes parsing, rendering, and round-trip."""
    bcl = _make_mock_bcl_dir(tmp_path, i7_cycles=9, i5_cycles=8, i5_rc="Y")
    meta = inspect_bcl_dir(bcl)

    csv_path = tmp_path / "split_template.csv"
    rows = [
        [
            "Sample_ID",
            "Index",
            "Index2",
            "Sample_Project",
            "Assay",
            "Library",
            "Condition",
            "Channel_Bin",
            "Rep",
            "Extra_Notes",
            "Requested_Reads_M",
        ],
        # LABEL-seq: Library left blank -> falls back to Sample_Project; Extra_Notes carries reseq_of
        [
            "EGFR_SB1_HSP90i_Flag_1_reseq_20261125",
            "CAGGATAA",
            "GAGTCTGT",
            "EGFR_SB1",
            "labelseq_abundance",
            "",
            "HSP90i",
            "Flag",
            "1",
            "reseq_of=20261125",
            "50",
        ],
        # Sort-seq: Channel_Bin -> bin=Q1
        [
            "F8_MAVE2_anti-A2_Q1_Rep1",
            "ATGAGTAC",
            "TTAACAAC",
            "F8_MAVE2",
            "sortseq",
            "F8_MAVE2",
            "anti-A2",
            "Q1",
            "1",
            "",
            "50",
        ],
        # Growth: Channel_Bin -> channel=TP4
        [
            "RET_SB2_DMSO_TP4_Rep1",
            "GACTTCGTA",
            "TAGTTAGC",
            "RET_SB2",
            "growth",
            "RET_SB2",
            "DMSO",
            "TP4",
            "1",
            "",
            "45",
        ],
        # Barcode QC: blank Condition/Channel_Bin/Rep, stage in Extra_Notes
        [
            "ETV6_Act_prePacBio_QC",
            "TGCATAGC",
            "CCTGAAGA",
            "ETV6_Act",
            "barcode_qc",
            "ETV6_Act",
            "",
            "",
            "",
            "stage=pre_pacbio_qc",
            "10",
        ],
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        csv.writer(fh).writerows(rows)

    parsed = parse_sample_sheet(csv_path)
    assert len(parsed.samples) == 4
    by_id = {s.sample_id: s for s in parsed.samples}

    assert (
        by_id["EGFR_SB1_HSP90i_Flag_1_reseq_20261125"].pipeline_notes
        == "pipeline=labelseq; library=EGFR_SB1; assay=labelseq_abundance; condition=HSP90i; channel=Flag; rep=1; reseq_of=20261125"
    )
    assert by_id["EGFR_SB1_HSP90i_Flag_1_reseq_20261125"].library == "EGFR_SB1"
    assert (
        by_id["F8_MAVE2_anti-A2_Q1_Rep1"].pipeline_notes
        == "pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1"
    )
    assert (
        by_id["RET_SB2_DMSO_TP4_Rep1"].pipeline_notes
        == "pipeline=growth; library=RET_SB2; assay=growth; condition=DMSO; channel=TP4; rep=1"
    )
    assert (
        by_id["ETV6_Act_prePacBio_QC"].pipeline_notes
        == "pipeline=barcode_qc; library=ETV6_Act; assay=barcode_qc; stage=pre_pacbio_qc"
    )

    report = validate_and_prepare_sheet(parsed, bcl_meta=meta)
    assert report.ok is True
    assert report.n_with_pipeline_notes == 4
    assert not any("unrecognized assay" in w.lower() for w in report.warnings)

    v2_text = render_bclconvert_samplesheet(parsed, report, bcl_meta=meta)
    data_block = v2_text.split("[BCLConvert_Data]")[1]
    for col in (
        "custom_assay",
        "custom_library",
        "custom_condition",
        "custom_channel_bin",
        "custom_rep",
        "custom_extra_notes",
        "custom_pipeline_notes",
    ):
        assert col in data_block

    # Round-trip the rendered v2 SampleSheet.csv and confirm identical pipeline_notes (no duplicate keys)
    v2_path = tmp_path / "SampleSheet_v2.csv"
    v2_path.write_text(v2_text, encoding="utf-8")
    reparsed = parse_sample_sheet(v2_path)
    assert reparsed.source_format == "bclconvert_v2"
    for orig, rt in zip(parsed.samples, reparsed.samples):
        assert rt.pipeline_notes == orig.pipeline_notes
        assert rt.assay == orig.assay
        assert rt.extra_notes == orig.extra_notes

    # Unrecognized Assay triggers a non-blocking warning
    bad_csv = tmp_path / "bad_assay.csv"
    with bad_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample_ID", "Index", "Index2", "Assay", "Library", "Condition", "Extra_Notes"])
        w.writerow(["S_bad", "CAGGATAA", "GAGTCTGT", "mystery_assay", "LIB1", 'DMSO, "10uM"', 'note="a, b"'])
    parsed_bad = parse_sample_sheet(bad_csv)
    rep_bad = validate_and_prepare_sheet(parsed_bad)
    assert rep_bad.ok is True
    assert any("unrecognized assay" in w.lower() for w in rep_bad.warnings)
    # Rendered SampleSheet.csv must never contain double quotes or embedded commas in custom_* cells
    v2_bad = render_bclconvert_samplesheet(parsed_bad, rep_bad)
    assert '"' not in v2_bad
    assert "DMSO 10uM" in v2_bad


