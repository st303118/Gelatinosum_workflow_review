# Main DESeq2 model

The input matrices and complete original reference tables are included. A rerun does not require raw reads or annotation databases.

Recorded runtime: R 4.5.3, DESeq2 1.50.2, BiocParallel 1.44.0 and OpenBLAS 0.3.34; see `R_sessionInfo.txt`. From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
RNASEQ_WORKERS=4 Rscript --vanilla scripts/run_rhodophyta_deseq2.R \
  data/rhodophyta/estimated_counts.tsv.gz \
  data/rhodophyta/effective_lengths.tsv.gz \
  data/rhodophyta/TPM.tsv.gz \
  data/rhodophyta/samples.tsv results/main

python3 scripts/verify_portable.py data/expected/main results/main results/main_verification.json
python3 tests/test_verifier.py
```

Use a new output directory for each run. The script preserves the executed clean R session, four R workers and one thread per numerical library. The verifier compares numerical fields, missingness, convergence and count-filter/direction flags for every transcript and contrast. Its tests deliberately alter values and missingness; they test the comparator rather than the biological model.

```r
condition <- factor(condition, levels = c("M", "L", "H"))
design <- ~ condition
```

There are four independent samples per condition according to the corrected author metadata. No batch, pairing, inferred sample relabeling or sample exclusion was added. Counts are Salmon estimated fragments, not raw integer observations; the native importer rounds them and retains effective lengths. The `tximport` package itself was not run in the original analysis.

Normalization is estimated across all 35,681 Rhodophyta-hit transcripts before retaining counts >=10 in >=4 libraries, leaving 16,636 fitted transcripts. No transcript-to-gene aggregation is performed. The exact fitting call, contrasts, BH adjustment, independent filtering and Cook handling are in `scripts/run_rhodophyta_deseq2.R`.

The numerical reproduction passed for all 107,043 exported rows, with nominal calls of 161 H/M, 37 L/M and 144 H/L (283 unique). `reproduction_verification.json` records that result. The 283-transcript union does not have a separate joint FDR guarantee. Calibration checks in [04_calibration](../04_calibration/README.md) remain unfavorable; reproducing the model does not establish calibrated error rates.
