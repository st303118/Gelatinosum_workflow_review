# Workflow sources and external inputs

[From reads to counts](from_reads.md) gives the executed sequence, script names and scientific settings. [Expression and reporting](expression_and_reporting.md) locates the later models and enrichment methods. `source_index.tsv` links every retained original source to its checksum and prior location. The original paths are preserved under `source/`.

These sources were written for ASU SOL and retain its paths, source bindings and site-specific validation. They are not a new one-command portable pipeline. Only the main count-to-DE route and the review-figure builders have standalone entrypoints here. Historical aliases and imported earlier code remain where needed to interpret the executed implementation; their presence does not imply that every older analysis was rerun.

Raw reads, large assemblies/BAMs and database snapshots are outside this repository. Independent raw-read-to-annotation recreation requires their original identities and access. Public read/assembly accessions and some institutional reference release identifiers are still pending. `reference_requirements.json` distinguishes content checksums from weaker filesystem observations and lists the missing external records. The current database release must not silently substitute for the one used here.

`trinity_environment.yml` and the main R session record software provenance; they do not guarantee that every historical database or tool environment can be recreated without those external inputs.

Every included original scientific source file is retained unchanged. New review plotting/configuration scripts are identified separately by their location outside `source/`.
