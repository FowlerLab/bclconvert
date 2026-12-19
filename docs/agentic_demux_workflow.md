# Agentic Demultiplexing Workflow (`bclconvert` → `seqtoscore`)

Instead of hand-editing `SampleSheet.csv` files, fighting NextSeq 2000 `Index2` reverse-complement bugs, or manually writing SGE scripts, give an AI agent a one-sentence prompt once the raw Illumina run folder is moved into `/net/fowler/vol1/shared/raw_data/illumina/`:

> *"Demux `/net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5` using tab `12172026_p4_50` from Fowler Lab LABELseq NGS Sample Sheets."*

## Step-by-Step Flow

1. **Stage & Verify Raw BCLs (with Pre-Write Confirmation Gate):** If the run is in `/net/fowler/vol1/instrument/nextseq/3rdfl_phoenix2000/<run_id>` (or another instrument landing folder), agent checks **both** `RTAComplete.txt` and `CopyComplete.txt`, verifies the destination path `/net/fowler/vol1/shared/raw_data/illumina/<run_id>` does **not** already exist, and asks the user to confirm the exact source → destination paths before submitting `00_ingest.sge` (`bclconvert ingest-sge`) for copy + parallel SHA-256 verification (`ingest_manifest.json`).
2. **Inspect & Check Primary Record:** Agent checks `/net/fowler/vol1/shared/raw_data/illumina/runs.tsv` to avoid duplicating an existing demux, reads any dataset-local `AGENTS.md`, and runs `bclconvert inspect-bcl` on `RunInfo.xml` & `RunParameters.xml`.
3. **Fetch & Convert Sheet:** Agent exports the Google Sheet tab read-only and runs `bclconvert convert-sheet --bcl-dir <run>`. It flags sanitized `Sample_ID` renames, mixed-length `OverrideCycles`, index collisions, 2-channel all-`G` dark cycles, and missing `pipeline_notes`.
4. **1-Tile Empirical Probe (`00_probe.sge`):** Runs `bcl-convert/4.4.6` on a single tile (`~15 s` on a compute node) and checks `Top_Unknown_Barcodes.csv` across all `(i7, i5)` orientations. If any primer group has legacy `bcl2fastq` reverse-complemented `index2`, the probe catches it immediately and tells you the exact `--revcomp-index2` / `--revcomp-i5-project` flag to apply.
5. **Pre-Launch Confirmation Gate:** Agent displays a summary table (paths, sample count, `OverrideCycles`, probe `% demuxed`, `Sample_ID` renames, `pipeline_notes` status) and waits for explicit user approval.
6. **SGE Demux, Verify & Primary Record:** Submits `01_bclconvert.sge` (`module load bcl-convert/4.4.6`), isolates `Undetermined` into `<run>/demux/undetermined/`, runs `qc`, writes `provenance.json`, locks `<run>/demux/` read-only, runs `verify --strict`, and atomically updates `raw_data/illumina/runs.tsv` & `runs.html`.
7. **Slack `#ngs_sequencing` Announcement:** Agent previews the run summary + native multi-page `demux_qc_summary.pdf` in dry-run mode and posts with `--send` only after user confirmation.
8. **Instrument Drop Cleanup Prompt:** Agent runs `bclconvert cleanup-source <run>` (dry-run preview confirming both `ingest_manifest.json` SHA-256 verification and `verify --strict` passed) and prompts the user before running `--confirm-delete` (or hands over the exact `rm -rf` command).
9. **Zero-Touch Handoff to `seqtoscore`:** Because `<run>/demux/SampleSheet.csv` carries `custom_pipeline_notes`, any lab member can immediately run `seqtoscore` pointing at `/net/fowler/vol1/shared/raw_data/illumina/<run_id>` (or `<run_id>/demux`) paired with PacBio BC LUTs from `/net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/<pacbio_run_id>/`.
