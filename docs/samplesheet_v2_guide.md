# Wet-Lab Guide: `template_bclconvert` & `bcl-convert/4.4.6` Sample Sheets

When preparing a new Illumina sequencing pool in **Fowler Lab LABELseq NGS Sample Sheets**, duplicate the **`template_bclconvert`** tab and name it `YYYYMMDD_<kit>` (e.g., `20261219_P4_50`).

## 5 Quick Rules

1. **Keep `Sample_ID` space-free (`[A-Za-z0-9_-]` only):**
   - Good: `EGFR_SB1_HSP90i_Flag_1`, `RET_SB2_DMSO_Halo_2_reseq_20261125`
   - Avoid spaces, parentheses, or slashes (`bcl-convert` rejects them; `bclconvert convert-sheet` will sanitize them and log the renames).
2. **Enter `Index` (i7) and `Index2` (i5) in standard FORWARD orientation (uppercase ACGT):**
   - On NextSeq 1000/2000, `RunInfo.xml` sets `IsReverseComplement="Y"` for Index 2, so **`bcl-convert` automatically reverse-complements `Index2`**.
   - **Do NOT manually reverse-complement `Index2`** like we used to do for `bcl2fastq`! (If you're converting an older legacy tab where `index2` was already reverse-complemented, `bclconvert probe` will detect it automatically in 15 seconds and recommend `--revcomp-index2`.)
3. **Fill in `Sample_Project` and `pipeline_notes`:**
   - `Sample_Project` groups your samples in the demux QC report and `#ngs_sequencing` Slack summary (e.g., `EGFR_SB1`, `F8_MAVE2`, `RET_SB2`).
   - `pipeline_notes` carries semicolon-separated `key=value` tags into `[BCLConvert_Data]` as `custom_pipeline_notes`, so downstream `seqtoscore import-sheet` works with zero manual manifest editing:
     - **LABEL-seq:** `pipeline=labelseq; library=RET_SB2; assay=labelseq_abundance; condition=DMSO; channel=Flag; rep=1`
     - **Sort-seq / FACS:** `pipeline=sortseq; library=F8_MAVE2; assay=sortseq; condition=anti-A2; bin=Q1; rep=1`
     - **Growth / Selection:** `pipeline=growth; library=GRIN2A_abu; assay=growth; condition=0728Blocker; channel=selected; rep=1`
     - **Pre-PacBio BC QC:** `pipeline=barcode_qc; library=ETV6_Act; stage=pre_pacbio_qc`
4. **Mixed index lengths (e.g., 9-bp RYC + 8-bp LABEL-seq) work automatically:**
   - Just enter each sample's exact index sequence in `Index` and `Index2`. `bclconvert convert-sheet --bcl-dir <bcl_dir>` reads the physical cycles from `RunInfo.xml` and generates exact per-sample `OverrideCycles` for `bcl-convert/4.4.6`.
5. **Keep the `PhiX` row at the bottom:**
   - Filling in PhiX's `Requested_Reads_M` / `Pool_Pct` computes the pooling math AND gives `bclconvert qc` your expected PhiX % baseline while automatically excluding PhiX from `[BCLConvert_Data]`.
