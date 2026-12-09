# Batrachospermum gelatinosum: coauthor review

Data, figures and code addressing the read-composition, model and light-harvesting questions raised during manuscript review. The manuscript and its original results have not been changed.


## Start here

| Question | Evidence |
|---|---|
| How much of each library supports the different groups? | [Read-composition figure](01_read_composition/figures/read_composition.png), [read counts](01_read_composition/data/all12_input_read_and_fragment_counts.tsv) and [animal/bacterial/other-lineage support](01_read_composition/data/other_lineage_read_support.tsv) |
| Are nuclear light-harvesting candidates represented? | [Coverage and uncertainty figure](02_nuclear_candidates/figures/nuclear_LHC_coverage.png), [candidate table](02_nuclear_candidates/data/nuclear_LHC_quantification_review.tsv) and [annotation evidence](02_nuclear_candidates/README.md) |
| How was expression modeled? | [DESeq2 code and rerun instructions](03_deseq2/README.md), with counts, effective lengths, sample labels and complete reference results |
| What did the power checks show? | [Calibration figure](04_calibration/figures/calibration_warning.png) and [simulation assumptions and results](04_calibration/README.md) |
| What happened before DESeq2? | [Ordered workflow guide](workflow/from_reads.md), [source index](workflow/source_index.tsv) and original scientific sources |

The Rhodophyta-hit set contains 35,681 transcripts, or 5.1% of the assembly. Mappings confined to that set account for **18.8% of corrected input individual reads**, ranging from **10.4% to 32.6%** by library. Animal-only lineage support accounts for 7.9% and bacterial-only support for 1.0% of pooled input reads. Taxonomically unresolved-only support remains substantial at 35.2%. These are mapping-support categories, not confirmed species identities or organism abundances.

## Model and current interpretation

Salmon estimated counts and effective lengths were imported through `DESeqDataSetFromTximport`. Normalization was estimated within the fixed Rhodophyta-hit set before retaining transcripts with at least 10 counts in at least four libraries. Wald tests used per-comparison BH-adjusted P < 0.05, independent/Cook filtering, no automatic count replacement and no fold-change cutoff. H/M and L/M are primary; H/L is secondary.

The original model returned 161, 37 and 144 nominal DE transcripts, respectively: 283 unique transcripts. An independent rerun reproduced all 107,043 exported rows. **Numerical reproduction does not validate FDR calibration.**
