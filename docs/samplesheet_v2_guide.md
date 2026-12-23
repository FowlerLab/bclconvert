# Wet-Lab Guide: `template_bclconvert` & `bcl-convert/4.4.6` Sample Sheets

When preparing a new Illumina sequencing pool in **Fowler Lab LABELseq NGS Sample Sheets**, duplicate the **`template_bclconvert`** tab and name it `YYYYMMDD_<kit>` (e.g., `20261219_P4_50`).

## 5 Quick Rules

1. **Keep `Sample_ID` space-free (`[A-Za-z0-9_-]` only) using `<Library>_<Condition>_<ChannelOrBin>_<Rep>`:**
   - Good: `EGFR_SB1_HSP90i_Flag_1`, `EGFR_SB2_Untreated_Halo_2`, `RET_SB2_DMSO_Halo_2_reseq_20261125`
   - Avoid spaces, parentheses, or slashes (`bcl-convert` rejects them; `bclconvert convert-sheet` will sanitize them and log the renames).
2. **Enter `Index` (i7) and `Index2` (i5) in standard FORWARD orientation (uppercase ACGT):**
   - On NextSeq 1000/2000, `RunInfo.xml` sets `IsReverseComplement="Y"` for Index 2, so **`bcl-convert` automatically reverse-complements `Index2`**.
   - **Do NOT manually reverse-complement `Index2`** like we used to do for `bcl2fastq`! (If you're converting an older legacy tab where `index2` was already reverse-complemented, `bclconvert probe` will detect it automatically in 15 seconds and recommend `--revcomp-index2`.)
3. **Fill in canonical `Sample_Project` and `seqtoscore` columns (`Assay`, `Library`, `Condition`, `Channel_Bin`, `Rep`, optional `Extra_Notes`):**
   - **`Sample_Project`:** Use the canonical tile/library name (or pooled group) — e.g., `EGFR_SB1`, `EGFR_SB2`, `EGFR_SB1_SB2`, `F8_MAVE2`, `ETV6` — **never** paste individual `Sample_ID`s here. Controls grouping in `runs.tsv`, the QC report/PDF plots, and `#ngs_sequencing` Slack bullets.
   - **`Library`:** Canonical `<GENE>_<TILE>` (or `<GENE>` for single-tile ORFs; pooled in one tube: `EGFR_SB1+EGFR_SB2`) — **no** PacBio `bc####_` prefix and **no** `_abu`/`_act` suffix (the assay is already in `Assay` and the exact LUT path is recorded in `seqtoscore` `config.yaml`).
   - **`Condition`:** Use standardized condition names so cells stitch cleanly across runs and tiles:
     - Unperturbed baseline: **`Untreated`** (canonical — avoid `untreated`, `No_treatment`, `Norm`)
     - Vehicle controls: **`DMSO`**, `EtOH`, `Water`
     - Perturbations / binders: **`HSP90i`**, **`SerumStarve`**, `anti-A2`, `0728Blocker` (append dose if multi-dose, e.g., `HSP90i_100nM`)
   - **`Assay`** (dropdown): `labelseq_abundance`, `labelseq_activity`, `labelseq_interaction`, `sortseq`, `growth`, or `barcode_qc`. `bclconvert convert-sheet` automatically infers `pipeline=` from `Assay`, falls back `Library` to `Sample_Project` if blank, maps `Channel_Bin` (`Flag`/`Halo`, `pEM1`/`E40`, `Strep`/`Flag`, `Q1`–`Q4`, `T0`..`Tn`) to `bin=` or `channel=`, and emits both `custom_*` columns and `custom_pipeline_notes` into `[BCLConvert_Data]`:
     - **LABEL-seq:** `Assay=labelseq_abundance`, `Library=EGFR_SB2`, `Condition=Untreated`, `Channel_Bin=Flag`, `Rep=1`
     - **Sort-seq / FACS:** `Assay=sortseq`, `Library=F8_MAVE2`, `Condition=anti-A2`, `Channel_Bin=Q1`, `Rep=1`
     - **Growth / Selection:** `Assay=growth`, `Library=GRIN2A`, `Condition=0728Blocker`, `Channel_Bin=T4`, `Rep=1`
     - **Pre-PacBio BC QC:** `Assay=barcode_qc`, `Library=ETV6` (leave `Condition`, `Channel_Bin`, `Rep` blank; put `stage=pre_pacbio_qc` in `Extra_Notes`)
   - **`Extra_Notes` (leave blank for standard samples):** Only needed for rare or run-specific `key=value` tags (semicolon-separated), such as:
     - Deeper re-sequencing of the same tubes: `reseq_of=YYYYMMDD` (pools counts with the earlier run)
     - Independent repeat of an earlier run: `repeat_of=YYYYMMDD` (kept as a separate replicate)
     - Pre-PacBio barcode QC stage: `stage=pre_pacbio_qc`
     - Any custom/override flag (e.g., `merge_mode=sum`, `merge_mode=separate_rep`)
   - *(Legacy tabs that still use a single `pipeline_notes` column remain 100% supported.)*
4. **Mixed index lengths (e.g., 9-bp RYC + 8-bp LABEL-seq) work automatically:**
   - Just enter each sample's exact index sequence in `Index` and `Index2`. `bclconvert convert-sheet --bcl-dir <bcl_dir>` reads the physical cycles from `RunInfo.xml` and generates exact per-sample `OverrideCycles` for `bcl-convert/4.4.6`.
5. **Keep the `PhiX` row at the bottom:**
   - Filling in PhiX's `Requested_Reads_M` / `Pool_Pct` computes the pooling math AND gives `bclconvert qc` your expected PhiX % baseline while automatically excluding PhiX from `[BCLConvert_Data]`.
