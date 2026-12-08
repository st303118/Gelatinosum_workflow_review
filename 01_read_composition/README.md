# Read-level composition

[Figure](figures/read_composition.png) · [PDF](figures/read_composition.pdf)

The figure uses **all corrected input individual reads** as the denominator. Every read occupies one category: mappings confined to Rhodophyta-hit transcripts, other-lineage-supported transcripts, unresolved transcripts, cross-class alternatives, or no compatible mapping in the saved quantification input. Multiple alignments do not count a read more than once. Compatible mapping is not proof of taxonomic identity.

`data/all12_input_read_and_fragment_counts.tsv` also includes fragment counts. Read and fragment denominators must not be mixed. `data/other_lineage_read_support.tsv` separates animals, bacteria and other reported lineages within other-lineage-only support; alternatives among those lineages remain a mixed category. `data/library_QC_context.tsv` provides the earlier library-level QC context. Its Bowtie 2 mapping percentages have different alignment/filtering rules from this compatible-mapping audit.

The source BAMs were inspected without remapping. The original streaming counter is in `code/audit_mapped_taxonomy.py`; the exact classification map is included. Re-running the counter requires the original name-grouped BAMs and corrected input-read accounting. The portable figure code reads the completed count tables and makes no new taxonomic assignments.

Unresolved RNA is abundant. These results do not support dismissing all non-target or unresolved transcripts as low-abundance noise.
