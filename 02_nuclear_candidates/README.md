# Putative nuclear light-harvesting candidates

[Figure](figures/nuclear_LHC_coverage.png) · [PDF](figures/nuclear_LHC_coverage.pdf)

The panel comprises fifteen conventional LHC-family transcripts with Rhodophyta-hit support, occupying ten native Trinity groups. Nuclear encoding and host origin remain putative. Shared-plastid and competing-origin flags are retained. HliC-like is not counted as a conventional nuclear antenna protein.

- `data/nuclear_LHC_quantification_review.tsv`: the fixed panel, original count-filter status, group membership, estimated fragments in each library and uncertainty diagnostics.
- `data/candidate_bootstrap_by_library.tsv`: all 180 candidate/library combinations, including point estimates and bootstrap variance/CV.
- `data/original_ORF_evidence.tsv`, `original_Swiss_ORF_HSPs.tsv` and `original_eggNOG_candidate_evidence.tsv`: the existing functional evidence used for curation. `candidate_rules.json` records the screening rules.
- `data/main_model_candidate_DE.tsv`: original model results for the panel, including nonsignificant and unavailable statistics.

Thirteen transcripts pass the original count filter; none is significant in the saved main comparisons. After summing selected members, eight native groups pass the corresponding count filter. This is not eight DE genes.

All twelve libraries retained 30 Salmon bootstraps. The median bootstrap-variance/observed-within-light-variance ratio was 2.4% for this panel. That descriptive ratio supports estimation precision; it does not demonstrate adequate biological detection power. Bootstrap replicates are not biological replicates and do not capture misassembly, systematic mapping bias or origin error.

The calibration warning in [04_calibration](../04_calibration/README.md) prevents using the conditional detection rates as validated power estimates. Native groups are not confirmed genomic loci, and only already-selected hit members were summed.
