# AGENTS.md — Guide for AI Coding & Research Agents

This file provides practical instructions for AI agents (Antigravity, Claude Code, Codex, Cursor, etc.) running or extending **`bclconvert`** on behalf of Fowler Lab users.

## 1. What This Repo Does

`bclconvert` is the upstream Tier-0 sibling of [`subassembly_lite`](https://github.com/FowlerLab/subassembly_lite), [`seqtoscore`](https://github.com/FowlerLab/seqtoscore), [`dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis), and [`fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard). It converts raw Illumina BCL run folders stored in `/net/fowler/vol1/shared/raw_data/illumina/<run_id>/` and Fowler Lab Google Sheets pooling tables into validated, immutable demultiplexed FASTQs (`<run_id>/demux/`), self-contained QC reports (`demux_qc_report.html` + Slack-previewable `demux_qc_summary.pdf`), the cluster Illumina primary record (`raw_data/illumina/runs.tsv` + `runs.html`), and `#ngs_sequencing` Slack announcements.

- **Core Python + cluster `bcl-convert/4.4.6`:** Zero Conda, R, or Docker. Python tooling runs cleanly inside `uv`; actual demultiplexing invokes the UW GS cluster's `module load bcl-convert/4.4.6` binary on SGE compute nodes.

## 2. Repository Map

```text
bclconvert/
├── pyproject.toml                   # uv package metadata, deps, CLI entrypoint (`bclconvert`)
├── src/bclconvert/
│   ├── cli.py                       # Click CLI: inspect-bcl, ingest, ingest-sge, convert-sheet, probe, sge-script, run, qc, verify, catalog, cleanup-source, notify-slack
│   ├── bcl_meta.py                  # RunInfo.xml & RunParameters.xml parser (cycles, IsReverseComplement, instrument, kit, first tile)
│   ├── ingest.py                    # Instrument drop -> raw_data/illumina/ copy + parallel SHA-256 verification + guarded cleanup-source
│   ├── sheet.py                     # Messy Google Sheet / bcl2fastq v1 -> strict bcl-convert v2 converter + validator + OverrideCycles + Hamming/dark-cycle checks
│   ├── probe.py                     # Fast 1-tile bcl-convert empirical probe (catches NextSeq 2000 i5 double-revcomp & OverrideCycles errors in ~15s)
│   ├── runner.py                    # bcl-convert/4.4.6 execution, Undetermined isolation, pooling-sheet archiving, read-only locking
│   ├── sge.py                       # UW GS SGE script generator (`00_probe.sge`, `01_bclconvert.sge`, `submit.sh`)
│   ├── qc.py                        # Reports/* + pooling targets -> summary.json, demux_qc_report.html, demux_qc_summary.pdf
│   ├── provenance.py                # provenance.json, verify --strict, and NFS-safe runs.tsv + runs.html primary record
│   └── slack.py                     # Pure-Python Slack Bot notifier + QC PDF uploader (#ngs_sequencing)
├── tests/
│   └── test_bclconvert.py           # Deterministic unit + end-to-end tests
└── docs/
    ├── samplesheet_v2_guide.md      # Using `template_bclconvert` + bcl-convert v2 rules
    ├── agentic_demux_workflow.md    # End-to-end agent interview, 1-tile probe, confirmation gate & seqtoscore handoff
    └── slack_notifications.md       # Shared lab Slack bot setup (#ngs_sequencing)
```

## 3. Essential Commands

Always run through `uv` (set `MPLCONFIGDIR=/tmp/mpl_cache` in sandboxed environments):

```bash
uv sync --extra dev
MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v

# 0. Stage raw BCLs from instrument drop (e.g. /net/fowler/vol1/instrument/nextseq/3rdfl_phoenix2000/<run>)
#    into raw_data/illumina/<run> via compute node (copy + parallel SHA-256 verification)
uv run bclconvert ingest-sge /net/fowler/vol1/instrument/nextseq/3rdfl_phoenix2000/261218_VH00123_46_AACDEFGM5 \
  --dest-root /net/fowler/vol1/shared/raw_data/illumina \
  --sge-dir ~/antigravity/bclconvert_sge/261218_ingest --operator dfowler

# 1. Inspect BCL run metadata (RunInfo.xml + RunParameters.xml)
uv run bclconvert inspect-bcl /net/fowler/vol1/shared/raw_data/illumina/261218_VH00123_46_AACDEFGM5

# 2. Convert messy Google Sheet CSV export -> validated bcl-convert v2 SampleSheet.csv
uv run bclconvert convert-sheet gsheet_export.csv \
  --bcl-dir /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5 \
  -o SampleSheet.csv

# 3. Run 1-tile empirical orientation probe (on a compute node / qlogin with `module load bcl-convert/4.4.6`)
uv run bclconvert probe /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5 \
  --sheet SampleSheet.csv

# 4. Generate UW GS SGE submission scripts (00_probe.sge, 01_bclconvert.sge, submit.sh)
uv run bclconvert sge-script /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5 \
  --sheet SampleSheet.csv \
  --pooling-sheet gsheet_export.csv \
  --illumina-root /net/fowler/vol1/shared/raw_data/illumina \
  --operator dfowler

# 5. Verify completed demux & rebuild primary record (runs.tsv + runs.html)
uv run bclconvert verify /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux --strict
uv run bclconvert catalog /net/fowler/vol1/shared/raw_data/illumina

# 6. Preview (dry-run) or post demux summary + QC PDF to #ngs_sequencing
uv run bclconvert notify-slack /path/to/staged_demux \
  --cluster-path /net/fowler/vol1/shared/raw_data/illumina/261218_VH00123_46_AACDEFGM5/demux [--send]

# 7. Preview (dry-run) or clean up original instrument drop folder ONLY after ingest SHA-256 + demux verify pass
uv run bclconvert cleanup-source /net/fowler/vol1/shared/raw_data/illumina/261218_VH00123_46_AACDEFGM5 [--confirm-delete]
```

## 4. Strict UW GS Cluster Safety & Compute Rules

- **Allowed write targets only:** Never write, modify, move, or delete files outside `$HOME` (`~`) or `/net/fowler/vol1/shared/raw_data/illumina/<target_run>/demux*` and `/net/fowler/vol1/shared/raw_data/illumina/{runs.tsv,runs.html}` (unless explicitly approved by the user in the session). Note that PacBio BC LUTs from `subassembly_lite`, scored experiments from `seqtoscore`, and published multi-tile datasets from `dms_basic_analysis` live under `/net/fowler/vol1/shared/pipeline_outputs/` (`SUBASSEMBLY/<run_id>/`, `LABELSEQ/`, `SORTSEQ/`, `GROWTH/`, `LibraryBuild/`, `ASSEMBLED_DATASETS/<GENE>/`), never in `raw_data/`.
- **Mandatory Pre-Write Confirmation Gate for `raw_data/`:** Before writing **anything** inside `/net/fowler/vol1/shared/raw_data/` — whether staging raw BCLs via `bclconvert ingest` / `ingest-sge` OR launching demultiplexing into `<run>/demux/` — the agent **MUST** inspect the target directory first (`ls -la`) and prompt the user with a concise confirmation showing:
  1. Exact **source path** (instrument drop dir or BCL dir)
  2. Exact **destination path** to be written inside `raw_data/illumina/`
  3. Whether that destination is a **brand-new path** (never overwrite an existing non-empty run or `demux/` directory; both `bclconvert ingest` and `bclconvert run` refuse to overwrite non-empty targets by default)
  4. Wait for **explicit user confirmation** that the destination is the right place before launching the job.
- **Raw BCLs are strictly read-only:** Never modify, rename, or delete anything inside `<run>/Data/`, `<run>/InterOp/`, `RunInfo.xml`, or `RunParameters.xml`. Never auto-delete raw BCLs.
- **Never overwrite an existing verified `demux/` directory silently:** If re-demultiplexing is required (e.g. a sample index typo was discovered), write to a versioned directory (`<run>/demux_v2/`) and mark the old `provenance.json` `status: superseded`.
- **Dataset-local `AGENTS.md` progressive disclosure:** Before converting or probing a run, check for and read any `AGENTS.md` inside `/net/fowler/vol1/shared/raw_data/illumina/` or `<run>/`. Agents may create or update a dataset-local `AGENTS.md` inside `<run>/` (after confirming with the user) to record run-specific quirks (e.g. mixed custom primers or swapped indices).
- **Never run `bcl-convert` (even 1-tile `probe`) on login node `nexus3`:** Always run via SGE (`qsub 00_probe.sge` / `submit.sh`) or an allocated `qlogin` compute node. Note that non-login `ssh gs` shells need `/opt/sge/bin/lx-amd64` on `PATH` and `/opt/sge/default/common/settings.sh` sourced (avoid `set -u` while sourcing `/etc/profile` or module init due to `/etc/profile.d/Z97-byobu.sh`).
- **Never ask the user to paste passwords or Duo codes into chat:** Use an SSH `ControlMaster` session authenticated once by the user (`ssh -MNf gs`) and run commands with `ssh -o BatchMode=yes gs` so expired sessions fail cleanly instead of hanging.
- **Keep shared directories group-accessible (`fowlerlab`):** Ensure `runs.tsv` / `runs.html` remain `0o664` and `demux/` outputs are locked read-only (`--lock`, `0o444` files) once `verify --strict` succeeds.

## 5. Agentic Demux Interview & Launch Protocol

1. **Authenticate, locate & stage raw BCLs:** Verify `ssh -o BatchMode=yes gs` works and check `raw_data/illumina/runs.tsv` to confirm the run hasn't already been demuxed. If the run is still in an instrument drop folder (e.g. `/net/fowler/vol1/instrument/nextseq/3rdfl_phoenix2000/<run_id>`), check `RTAComplete.txt` & `CopyComplete.txt`, confirm with the user, and submit `00_ingest.sge` (`bclconvert ingest-sge`) to copy into `/net/fowler/vol1/shared/raw_data/illumina/<run_id>` and independently SHA-256 verify every file (`ingest_manifest.json`). Then run `bclconvert inspect-bcl <bcl_dir>` to inspect cycles, `IsReverseComplement`, kit, and completion markers.
2. **Fetch Google Sheet tab (read-only):** Export the specified tab from **Fowler Lab LABELseq NGS Sample Sheets** (`14EG_tpbGDmHR-IVqL8UzU29CKG7_qtu1z-jdrgkyqF8`) to a local/scratch CSV snapshot.
3. **Convert & statically validate:** Run `bclconvert convert-sheet` against `--bcl-dir`. Review all `Sample_ID` renames, mixed-length `OverrideCycles`, Hamming/dark-cycle warnings, and `pipeline_notes` coverage.
4. **Concise interview (only for genuine ambiguities):**
   - Confirm sanitized `Sample_ID` renames (spaces → `_`) and canonical naming: `Sample_Project` grouped by tile/library (`EGFR_SB1`, `EGFR_SB2`, `ETV6` — never per-sample IDs), canonical `Library` (`<GENE>_<TILE>` or `<GENE>` without PacBio `bc####_` prefixes or `_abu`/`_act` suffixes), and standardized `Condition` labels (**`Untreated`** for unperturbed baseline, **`DMSO`** for vehicle control, `HSP90i`, `SerumStarve`, etc.).
   - If `pipeline_notes` / split metadata columns are blank, offer to populate them now so downstream `seqtoscore` runs zero-touch.
   - Confirm handling of any collision warnings or missing `Index2`.
5. **Empirical 1-tile probe (strongly recommended on NextSeq 2000 & mixed-index runs):** Submit `00_probe.sge` (or run `bclconvert probe` on a compute node). Inspect `probe_result.json`:
   - If `status == "FAIL_ORIENTATION_FLIP"`, show the exact `Top_Unknown_Barcodes.csv` evidence to the user, confirm flipping `--revcomp-index2` (or `--revcomp-i5-project <grp>`), regenerate `SampleSheet.csv`, and re-probe until `PASS`.
6. **Mandatory Pre-Launch Confirmation Gate:** Before submitting `01_bclconvert.sge`, present a concise summary table:
   - Run ID, raw BCL path, target `<run>/demux/` path, `bcl-convert/4.4.6` module
   - Sample count, `OverrideCycles` mode (global vs per-sample), mismatch settings
   - 1-tile probe result (`% demuxed`, `n_nonzero/n_total`, i5 orientation status)
   - Any `Sample_ID` renames and `pipeline_notes` coverage
   - Wait for explicit user approval before calling `qsub`.
7. **Submit, verify & rebuild primary record:** Run `bash <sge_dir>/submit.sh`, monitor with `qstat`, verify `bclconvert verify <demux_dir> --strict` exits 0, and confirm `raw_data/illumina/runs.tsv` and `runs.html` updated cleanly.
8. **Post-Run Slack Summary to `#ngs_sequencing`:**
   - Pull the small `demux/{provenance.json,qc/summary.json,qc/demux_qc_summary.pdf}` locally (since cluster compute nodes lack outbound HTTPS).
   - Run `bclconvert notify-slack <local_stage> --cluster-path /net/fowler/vol1/shared/raw_data/illumina/<run>/demux` in default **dry-run preview** mode (messages include `@channel` / `<!channel>` by default; pass `--no-channel-mention` to suppress).
   - Show the exact drafted message and QC PDF attachment; post with `--send` **only after explicit user confirmation**.
   - Share the ready-to-use `seqtoscore` handoff path so lab members can immediately start variant scoring.
9. **Post-Demux Instrument Drop Cleanup Gate:** If the run was staged via `bclconvert ingest`, run `bclconvert cleanup-source <run_dir>` (dry-run preview — verifies both `ingest_manifest.json` `verified: true` and `verify --strict` on `<run_dir>/demux`). Show the user the verified source path, GB to reclaim, and SHA-256 tree digest, and **wait for explicit user confirmation** before running `--confirm-delete` (or handing the user the exact `rm -rf` command if owned by an instrument service account).

## 6. Critical Invariants

- **`bcl-convert` v2 strictness:** `Sample_ID` must match `[A-Za-z0-9_-]{1,100}`; extra metadata columns in `[BCLConvert_Data]` must start with `custom_` (`bcl-convert >= 4.1`); per-sample `OverrideCycles` requires omitting any global `OverrideCycles` from `[BCLConvert_Settings]`.
- **Undetermined isolation:** `Undetermined_S0_*.fastq.gz` is always moved into `<demux>/undetermined/` so `seqtoscore` FASTQ globs never ingest undetermined reads.
- **Lazy Matplotlib import:** Keep `matplotlib` imported inside plotting functions (`qc.py`) so CLI commands (`inspect-bcl`, `convert-sheet`, `verify`, `catalog`) stay instant.
- **Deterministic tests:** Every bug fix or new feature must include deterministic tests in `tests/test_bclconvert.py` and pass `MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v`.
