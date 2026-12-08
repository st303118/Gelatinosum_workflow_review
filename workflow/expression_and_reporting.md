# Expression analysis and reporting

The portable main-model command in the README starts with the original Salmon count, effective-length and TPM matrices. It estimates the same length-aware normalization factors, applies the original count filter, fits `~ condition` and exports all three contrasts. The complete reference tables include transcripts that were not tested; missing statistics are retained.

The original source tree is under `workflow/source/`, with the project-relative paths preserved. The following paths are relative to `source/gelatinosum_automation/` unless stated otherwise.

| Analysis | Source | Inputs and output |
|---|---|---|
| Count import and PCA | `count_vst_pca_v1_20261123/transform_pca.R` | Full-reference Salmon estimates restricted by the recorded set membership; count/length import, normalization and variance-stabilized PCA |
| Main expression contrasts | `deseq2_contrasts_v1_20261123/run_deseq2.R` | Imported model and corrected sample metadata; complete results for H/M, L/M and H/L |
| Whole-assembly sensitivity | `mixed_expression_extension_v1_20261125/scripts/run_mixed.R` | Same quantifications, with normalization and fitting repeated across the full eligible assembly; taxonomic summaries follow testing |
| Secondary lineage models | `other_lineage_deseq2_v1_20261127/run_group.R` | Fixed chironomid-, bdelloid- and diatom-related transcript sets; separate normalization/fits and both within-group and pooled-group BH results |
| Over-representation tests | `functional_followup_v1_20261124/enrichment.py` | Saved DE results and GO/KEGG mappings; eligible annotated transcripts define the background |
| Ranked enrichment | `data_for_gelatinosum_paper/light_response_final_v1_20261124/ranked_v5/scripts/run_ranked.R` | Relative to `workflow/source/`; saved Wald statistics, GO/KEGG sets, fgsea and CAMERA |
| Assembly-group sensitivity | `data_for_gelatinosum_paper/light_response_final_v1_20261124/grouping/scripts/assess_grouping.py` | Relative to `workflow/source/`; native Trinity group membership and representative-transcript checks |
| Other-lineage evidence | `audit_coextracted_lineages_20261127.py`, `profile_coextracted_lineages_20261127.py` | Completed reference matches and all twelve quantifications; lineage definitions and library profiles |

The original scientific sources retain their project-relative paths under `source/`. `source_index.tsv` gives the original location, checksum and review-package path for every source. Publication document-layout code and obsolete scheduling controllers are outside this review package. Raw inputs and large reference databases are required for an upstream rerun; the reference requirements file records the available identities and gaps.
