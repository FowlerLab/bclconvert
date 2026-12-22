# bclconvert

Fowler Lab raw Illumina BCL → validated demultiplexed FASTQ workflow powered by **`bcl-convert/4.4.6`** — built as the upstream Tier-0 sibling to [`FowlerLab/subassembly_lite`](https://github.com/FowlerLab/subassembly_lite), [`FowlerLab/seqtoscore`](https://github.com/FowlerLab/seqtoscore), [`FowlerLab/dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis), and [`FowlerLab/fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard).

- **Verified instrument ingest (`bclconvert ingest` / `cleanup-source`):** Copies runs from instrument drop folders (e.g., `/net/fowler/vol1/instrument/nextseq/3rdfl_phoenix2000/`) into `/net/fowler/vol1/shared/raw_data/illumina/<run_id>/` via SGE (`00_ingest.sge`), checks `RTAComplete.txt` & `CopyComplete.txt`, independently SHA-256 verifies every file (`ingest_manifest.json`), and guards instrument-drop cleanup behind both hash verification and `verify --strict` + user confirmation.
- **Messy lab Google Sheets → strict `bcl-convert` v2:** Automatically cleans `template_bclconvert` and legacy Fowler Lab pooling tabs (top calculator headers, `index1`, duplicate `Index_Plate_Well`, spaces in `Sample_ID`, lowercase indices, `#DIV/0!`, PhiX rows) and carries `custom_pipeline_notes` straight into `[BCLConvert_Data]` for zero-touch `seqtoscore` ingestion.
- **Mixed index lengths in one pass:** Reads physical cycles from `RunInfo.xml` and automatically emits per-sample `OverrideCycles` in `[BCLConvert_Data]` (e.g., 9-bp `RYC` + 8-bp LABEL-seq on the same NextSeq 2000 P4 flowcell).
- **1-tile empirical orientation probe (`bclconvert probe`):** Runs a ~15-second single-tile dry run and checks `Top_Unknown_Barcodes.csv` across all `(i7, i5)` orientations — eliminating the #1 `bcl2fastq` → `bcl-convert` NextSeq 2000 `IsReverseComplement="Y"` double-revcomp trap *before* burning cluster time.
- **Immutable storage + primary record + Slack QC PDF:** Outputs into `/net/fowler/vol1/shared/raw_data/illumina/<run_id>/demux/`, isolates `Undetermined` FASTQs, generates Actual-vs.-Requested Reads QC (`demux_qc_report.html` + `demux_qc_summary.pdf`), atomically rebuilds the lab primary record (`raw_data/illumina/runs.tsv` & `runs.html`), and posts dry-run-previewed summaries to `#ngs_sequencing`.

## Quick Start

```bash
# Install environment
uv sync --extra dev

# 1. Inspect RunInfo.xml / RunParameters.xml in the raw BCL directory
uv run bclconvert inspect-bcl /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5

# 2. Convert Google Sheet export -> strict bcl-convert v2 SampleSheet.csv
uv run bclconvert convert-sheet gsheet_export.csv \
  --bcl-dir /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5 \
  -o SampleSheet.csv

# 3. Generate UW GS SGE scripts (00_probe.sge, 01_bclconvert.sge, submit.sh)
uv run bclconvert sge-script /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5 \
  --sheet SampleSheet.csv \
  --pooling-sheet gsheet_export.csv \
  --illumina-root /net/fowler/vol1/shared/raw_data/illumina \
  --operator dfowler

# 4. Run 1-tile probe on SGE (or qlogin), confirm PASS, then submit full demux
qsub /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux/sge_jobs/00_probe.sge
bash /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux/sge_jobs/submit.sh

# 5. Preview (dry-run) and post Slack summary + QC PDF to #ngs_sequencing
uv run bclconvert notify-slack /path/to/staged_demux \
  --cluster-path /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux --send
```

## Shared Cluster Layout

Across the four Fowler Lab pipelines, `/net/fowler/vol1/shared/raw_data/` stores immutable raw instrument runs (plus verified Illumina `demux/` outputs), while all derived PacBio BC LUTs, variant-scoring runs, and assembled multi-tile datasets live under `/net/fowler/vol1/shared/pipeline_outputs/` (`SUBASSEMBLY/<run_id>/`, `LABELSEQ/`, `SORTSEQ/`, `GROWTH/`, `LibraryBuild/`, and `ASSEMBLED_DATASETS/<GENE>/`):

```text
/net/fowler/vol1/shared/raw_data/illumina/
├── runs.tsv                                      # Primary record TSV (atomic 0o664)
├── runs.html                                     # Searchable HTML run dashboard
└── <native_illumina_run_id>/                     # e.g. 261217_VH00123_45_AACDEFGM5
    ├── Data/                                     # Raw BCLs (untouched; prunable later)
    ├── InterOp/                                  # Instrument InterOp (kept permanently)
    ├── RunInfo.xml / RunParameters.xml
    └── demux/                                    # Locked read-only after verify --strict
        ├── SampleSheet.csv                       # Strict v2 sheet (+ custom_pipeline_notes)
        ├── gsheet_pooling_sheet.csv              # Verbatim Google Sheet archive (0444)
        ├── <Sample_ID>_S<N>_R1_001.fastq.gz
        ├── <Sample_ID>_S<N>_R2_001.fastq.gz
        ├── undetermined/                         # Isolated Undetermined_S0_*.fastq.gz
        ├── Reports/ & Logs/                      # Native bcl-convert outputs
        ├── qc/                                   # demux_qc_report.html, demux_qc_summary.pdf, summary.json
        ├── sge_jobs/                             # 00_probe.sge, 01_bclconvert.sge, submit.sh
        └── provenance.json                       # Traceability record read by `bclconvert catalog`
```

## Documentation

- **[Visual Lab Guide (2-page Quick Reference + Printable PDF)](https://fowler-web.gs.washington.edu/#guides/bclconvert)** — Live guide hosted in the Fowler Lab Dashboard ([Architecture Overview](https://fowler-web.gs.washington.edu/#guides/overview))
- [docs/samplesheet_v2_guide.md](docs/samplesheet_v2_guide.md) — Filling out `template_bclconvert` and `bcl-convert/4.4.6` v2 rules
- [docs/agentic_demux_workflow.md](docs/agentic_demux_workflow.md) — End-to-end agent workflow, 1-tile probe, and `seqtoscore` handoff
- [docs/slack_notifications.md](docs/slack_notifications.md) — Shared `#ngs_sequencing` Slack Bot setup
- [AGENTS.md](AGENTS.md) — Guide for AI coding & research agents
