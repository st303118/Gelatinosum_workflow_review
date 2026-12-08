"""Interpret verified endpoints and update manuscript tables without rewriting prior packages."""
import collections,shutil
import numpy as np
import pandas as pd
from common import *

def main():
 assert json.loads((O/'verification.json').read_text())['status']=='passed'
 # Audit the original marker sequences for every lost complete marker.
 t=pd.read_csv(O/'busco/marker_comparison.tsv',sep='\t');changed=set(t.loc[t.mixed_assembly.isin(['Complete','Duplicated'])&~t.inclusive_candidates.isin(['Complete','Duplicated']),'BUSCO_marker']);selected=set(frame('inclusive','H_vs_M').index);rows=[]
 for line in (O/'busco/mixed_reference_full_table.tsv').read_text().splitlines():
  if not line or line.startswith('#'):continue
  a=line.split('\t')
  if a[0] in changed:
   q=a[2].rsplit(':',1)[0];rows.append({'BUSCO_marker':a[0],'mixed_status':a[1],'inclusive_status':t.set_index('BUSCO_marker').loc[a[0],'inclusive_candidates'],'original_hit_transcript':q,'retained_in_inclusive_set':q in selected,'interpretation':'Input-membership context only; no transcript is rescued, relabelled or deleted.'})
 pd.DataFrame(rows).to_csv(O/'busco/Lost_complete_marker_input_context.csv',index=False)
 # Main/supplement tables now reflect the completed follow-up.
 shutil.copy2(O/'busco/BUSCO_mixed_vs_inclusive.csv',O/'tables/main/Table_BUSCO_mixed_vs_inclusive.csv')
 shutil.copy2(O/'enrichment/Primary_enriched_inclusive_terms_with_sensitivity.csv',O/'tables/main/Table_primary_GO_enrichment_with_sensitivity.csv')
 shutil.copy2(O/'enrichment/Enriched_term_specificity_review.csv',O/'tables/main/Table_enriched_term_functional_review.csv')
 summary=pd.read_csv(O/'enrichment/enrichment_summary.csv');summary[summary.resource=='inclusive'].to_csv(O/'tables/main/Table_GO_KEGG_family_summary.csv',index=False);summary[summary.resource=='conservative'].to_csv(O/'tables/supplement_strict/Table_strict_enrichment_summary.csv',index=False)
 rr=pd.read_csv(O/'transcript_review/functional_origin_review_summary.csv');rr[rr.resource=='inclusive'].to_csv(O/'tables/main/Table_FDR_function_origin_review_summary.csv',index=False)
 shutil.copy2(O/'transcript_review/ORF_query_version_audit.csv',O/'tables/supplement_inclusive/Table_ORF_query_version_audit.csv')
 ann=pd.read_csv(O/'transcript_review/All_FDR_transcript_function_origin_review.tsv.gz',sep='\t',keep_default_na=False);top=pd.read_csv(O/'tables/main/Top_FDR_transcripts_with_annotations.csv',keep_default_na=False)
 extra=['transcript_id','predicted_ORF_count','complete_predicted_CDS_count','longest_ORF_aa','new_function_specificity_flags','candidate_sources'];top.merge(ann[extra],on='transcript_id',how='left',validate='many_to_one').to_csv(O/'tables/main/Top_FDR_transcripts_with_annotations.csv',index=False)
 readiness=pd.read_csv(O/'tables/methods/Manuscript_readiness_audit.csv',keep_default_na=False)
 replacements={
 'GO/KEGG enrichment':('Complete and independently verified','Primary transcript ORA plus representative/no-filter and length/expression-score sensitivities; no KEGG discovery','Primary GO signals are fragile in representative sensitivity. Do not claim robust activated pathways.'),
 'BUSCO on selected inclusive resource':('Complete and verified','BUSCO6.1.0, eukaryota_odb12: C71 (S63,D8),F35,M23,n129; actual job2351530 completed0:0','Partial candidate resource; neither host purity nor near-complete gene recovery is established.'),
 'Actual FDR functional and origin review':('Complete at existing-annotation evidence level','All290 unique discoveries across both resources (283 inclusive); raw protein/KO/HSP/version audits and enriched-term review','Functions remain putative; precise substrates, species identity and mechanisms need stronger evidence if claimed.'),
 'Updated figures and full result tables':('Complete in this revised package','37 PNG/PDF/SVG figure options, full prior DE tables, new BUSCO/enrichment/review tables','Choose a concise set of main manuscript panels; keep sensitivity and negative results visible.')}
 for key,(status,evidence,action) in replacements.items():
  ix=readiness.component==key;assert ix.sum()==1;readiness.loc[ix,['status','evidence','remaining_action_or_limit']]=[status,evidence,action]
 readiness.to_csv(O/'tables/methods/Manuscript_readiness_audit.csv',index=False)
 policy=pd.read_csv(O/'tables/methods/Statistical_reporting_policy.csv');policy.loc[len(policy)]=['GO/KEGG enrichment','Primary one-sided transcript ORA, BH across collections per resource/contrast/direction','Existing FDR<0.05 foreground, no fold-change cutoff; exact eligible/annotated background, 5-500-member terms; sensitivity is reported, not selected for more discoveries.'];policy.to_csv(O/'tables/methods/Statistical_reporting_policy.csv',index=False)
 correction={'status':'resolved_source_version_mismatch_in_review_adapter','initial_check':'Review initially compared pre-Predict Swiss support HSP coordinates with final Predict protein lengths;12 HSP endpoints exceeded the wrong length.','observed_source':'Original stage source and receipts show Swiss/Pfam retention search on LongOrfs candidate proteins, followed by Predict start refinement.','strict_fix':'Use exact SHA-bound original query for HSP geometry; independently verify every final protein against its mapping and project overlap only with exact suffix sequence identity.','audit':{'reviewed_protein_versions':282,'refined_sequences':27,'all_final_sequences_exact_suffixes_of_original_queries':True,'Swiss_HSPs_valid_on_their_true_query_sequences':238},'thresholds_or_prior_results_changed':False,'searches_repeated':False}
 put(O/'provenance/ORF_query_version_review_correction.json',correction)
 stats={'status':'all_requested_endpoints_complete_and_verified','BUSCO_job':'2351530','BUSCO_allocation_elapsed':'00:03:34','BUSCO_complete_percent_exact':100*71/129,'BUSCO_single':63,'BUSCO_duplicate':8,'BUSCO_fragmented':35,'BUSCO_missing':23,'inclusive_FDR_transcripts_reviewed':283,'all_FDR_transcripts_reviewed_including_strict_only':290,'source_ORF_versions':282,'source_ORF_start_refinements':27,'source_HSPs_checked':238,'primary_enriched_GO_entries':5,'unique_primary_enriched_GO_terms':4,'primary_enriched_KEGG_entries':0,'primary_GO_entries_surviving_fixed_representative_q05':0,'enrichment_results_independently_checked':219864,'all_12_samples_and_selection_sets_unchanged':True,'figures':37,'new_figures':6,'manuscript_next':'Ready to draft factual computational Results/Methods; limit functional claims and reconcile existing documentary source issues.'};put(O/'results_summary.json',stats)
 report='''Takeaway: Inclusive-set BUSCO is55% complete; a few transcript-level GO signals are sensitive to redundancy checks.

The requested follow-up is complete for the Rhodophyta-supported transcript resource. BUSCO was run on the exact inclusive FASTA while GO/KEGG enrichment and existing-evidence review reused the completed expression and annotation results. The selected resource recovered just over half of the broad-eukaryotic markers as complete, with fewer duplicated markers than the mixed assembly. A small number of transcript-level GO signals involved translation-associated and protein-folding annotations, but none remained significant under the fixed assembly-group-representative sensitivity. The significant transcript lists and all origin/conflict flags were preserved. These results support a transparent candidate-transcript report and cautious functional hypotheses, rather than a near-complete species-specific transcriptome or a robust activated-pathway claim.

## Scientific context and question

The endpoint was to review the actual significant transcripts, test existing functional-category over-representation and assess marker recovery in the selected35,681-transcript inclusive resource. H/M and L/M remain primary contrasts and H/L secondary, with all12 original samples and original labels. Current analysis retains the later direct culture-design correction; the separate thesis/documentary discrepancy remains recorded and was not silently resolved. No sample regrouping, sequence exclusion, new annotation search, remapping, quantification or DESeq2 refit was performed.

## Lifecycle and evidence

Native Slurm BUSCO job2351530, its batch and extern steps completed0:0 in3min34sec. The fresh source-bound plan, held readback, stored script verification, registration, release and exact candidate/input checks are retained. The native proof is in busco/completion.json; selected FASTA SHA matches the previously frozen inclusive resource. BUSCO ran on SOL compute, not a login node. Local enrichment and review are native project extensions, not registered Workbench workflows; no registry entry is fabricated. Initial SSH authentication was restored by the user before submission.

## BUSCO findings

| Resource | Complete single | Complete duplicated | Fragmented | Missing | Total markers |
|---|---:|---:|---:|---:|---:|
| Complete mixed assembly | 50 | 35 | 30 | 14 |129|
| Inclusive candidates |63|8|35|23|129|

BUSCO6.1.0, MetaEuk7.bba0d80 and the same eukaryota_odb12 dataset (2025-07-01;456species) were used for both resources. Inclusive complete recovery is71/129=55.04%, versus85/129=65.89% in the mixed assembly. The inclusive set has27.13% fragmented and17.83% missing markers; complete duplicates are8/129=6.20%. All129 marker identities, statuses and selected input-sequence references were checked against the native summary. A full marker transition table and original-hit membership context are included.

This is a partial candidate resource. Reduced duplication can arise from taxonomic restriction or loss of redundant transcript copies; it is not proof of purity. Lower recovery can reflect annotation-based selection, fragmented transcripts and expression sampling as well as missing host transcripts; these causes are not separated here. The broad-eukaryotic reference has only129 markers and is not a Rhodophyta-specific completeness estimate. Original full-assembly and unresolved sequences remain preserved; no sequence was automatically rescued or discarded after seeing BUSCO.

## GO/KEGG enrichment findings

Existing native DESeq2 FDR<0.05 calls, without a fold-change screen, define the foreground. Each contrast uses transcripts with available adjusted p-values, intersected with usable annotation separately for GO BP/MF/CC and KEGG, as its background. Original GO annotations were resolved against frozen official go-basic2026-07-26, propagating only is_a and part_of within the same namespace. Ambiguous/unresolved obsolete IDs remain in a full audit rather than receiving guessed assignments. KEGG uses the frozen existing KO-to-pathway links, names and hierarchy; primary hypotheses were prespecified non-overview maps in Metabolism, Genetic Information Processing, Environmental Information Processing and Cellular Processes. Other map annotations remain in an excluded-membership evidence table.

All terms with5-500 background members were tested, including zero-foreground-hit terms. One-sided Fisher/hypergeometric p-values were BH-adjusted jointly across the four collections per resource/contrast/direction. Directions all/up/down were analyzed separately; comparisons and direction families are not one global study-wide error rate. A fixed highest-abundance representative per native assembly group and no-independent-filtering DE results provide sensitivity analyses; a secondary asymptotic efficient score adjusts for log length/expression and quadratic terms. This score does not remove dependence among related transcripts and very sparse strict foregrounds are not interpreted biologically.

| Contrast/list | GO term | Foreground members | Primary pooled q |
|---|---|---:|---:|
|H/M, all|Calcium-mediated signaling|8|0.017005|
|H/M, lower|Calcium-mediated signaling|8|0.005201|
|H/M, lower|Translational elongation|13|0.032131|
|H/L, higher|Protein folding|9|0.003047|
|H/L, higher|Protein maturation|11|0.003047|

No KEGG pathway and no L/M or strict-resource category passed the primary pooled q<0.05 criterion. None of the five GO result entries remains q<0.05 under the fixed representative sensitivity. H/L folding/maturation results also do not survive the no-independent-filtering analysis; maturation is outside the fixed500-member size ceiling in that expanded universe. Loss of significance under these sensitivities can reflect feature choice, redundancy or reduced power, and is not proof that every primary result is false. Independent native R reproduced all219,864 Fisher/BH rows across54 families and all five primary enriched score tests; the maximum absolute score-p difference was8.19e-18.

## Significant-transcript and functional interpretation

All283 unique inclusive discoveries and seven additional strict-only discoveries were reviewed, for290 unique transcripts. Exact original protein-map/eggNOG receipts and all32 annotation chunks were rechecked; all117,204 original protein annotation rows were accounted for and the reviewed KO unions matched. Per-transcript tables include original titles, GO/KO/domain fields, effect uncertainty, all origin/compartment flags, ORF completeness/multiplicity and functional-specificity warnings. These are transcript units, not validated gene counts.

The H/M calcium term contains seven members carrying EF1-alpha KO K03231 and one cation-transporting ATPase-associated member. The translational-elongation entry contains ten EF1-alpha-associated members among13 transcripts. Such memberships include repeated family/fragment evidence and transferred pleiotropic functions; they do not establish a distinct calcium-response pathway or independent regulation of13 genes. The H/L lists contain plausible DnaJ/HSP40, BiP, endoplasmin, chaperonin and calnexin homologues. Some have multiple KO assignments or competing lineage evidence. Folding and maturation memberships overlap substantially and are not independent biological confirmations. Protein-folding/translation hypotheses can be discussed cautiously, without claiming pathway activation or a confirmed host mechanism.

The ORF audit initially exposed a source-version error in the new review adapter: retained Swiss-Prot support HSPs came from pre-Predict LongOrfs queries, whereas the adapter used final Predict lengths. The original query and final protein files were retrieved with their exact source checksums. Among282 reviewed protein versions,27 final sequences have refined starts and are exact suffixes of the original query. All238 saved HSPs have valid coordinates on the correct original query; any projection to the final sequence is explicitly based on exact suffix identity. No scientific alignment, threshold, source sequence, original classification or DE result was changed, and no search was repeated. The original failed review checks and the corrected source-aware audit are preserved.

## Artifacts

Results: all prior full/significant DE tables, updated main summary tables, all enrichment terms and exact foreground/background memberships, sensitivity results, complete FDR annotation review, source-level protein evidence, BUSCO summaries/marker calls and marker comparisons.

QC and visual reports:37 PNG/PDF/SVG figure options, including six new views: mixed/inclusive BUSCO, GO/KEGG enrichment with sensitivities, selected homologue effect intervals, coding/origin evidence, enrichment selection-bias diagnostics and enriched-member VST profiles. Existing strict and other-lineage sections remain separate. The review PDF is a gallery of options, not a requirement to include all panels in the paper.

Provenance: scientific design, immutable BUSCO plan/source hashes/execution/release, actual accounting, frozen GO ontology and KEGG identities, original ORF stage receipts, reviewed sequence subsets, failed/corrected review evidence and independent R/statistical verification.

## Limitations and next step

No execution blocker remains for the requested work. The main candidate definition remains any taxon-resolved red-algal support, with weak/conflicting hits retained. Thus FDR and enrichment cannot by themselves confirm species identity, nuclear origin or exact function. BUSCO indicates partial recovery; neither completeness nor gene-level independence should be exaggerated. Primary GO signals are sensitivity-dependent and do not support strong pathway-mechanism claims. Previously curated fold-change examples remain historical and are not substituted for current FDR discoveries.

The computational Results, Methods and figure/table evidence are now available for manuscript drafting. Remaining work is to select concise main panels, finalize claim scope, reconcile the retained thesis with the later corrected culture record and unit inconsistencies, refresh primary literature/tool/database citations and confirm data/code deposition/accessions. A validated gene aggregation, targeted marker-rescue/origin study or experimental functional validation is optional for stronger claims, not an automatic rerun. No further broad annotation, alignment or expression model is required merely to write an accurately scoped paper.

Method references: [GO enrichment and experimental background guidance](https://geneontology.org/docs/go-enrichment-analysis/), [GO ontology/propagation guidance](https://geneontology.org/docs/download-ontology/), [BUSCO user guide](https://busco.ezlab.org/busco_userguide.html).
'''
    # Insert spaces in compact numerical prose without changing technical identifiers.
 for before,after in [('is55','is 55'),('selected35','selected 35'),('all12','all 12'),('in3min34sec','in 3 min 34 sec'),('in the mixed','in the mixed'),('dataset (2025-07-01;456species)','dataset (2025-07-01; 456 species)'),('only129','only 129'),('with5-500','with 5-500'),('against frozen official go-basic2026','against frozen official go-basic 2026'),('All283','All 283'),('for290','for 290'),('all32','all 32'),('all117','all 117'),('among13','among 13'),('of13','of 13'),('Among282','Among 282'),('versions,27','versions, 27'),('All238','All 238'),('reports:37','reports: 37'),('all219','all 219'),('across54','across 54'),('were checked','were checked')]:report=report.replace(before,after)
 (O/'result_review.md').write_text(report)
 (O/'README.txt').write_text('''Functional follow-up and revised manuscript results | November24,2026

Open START_HERE.html or review/Functional_followup_results_review.pdf.
Read result_review.md for interpretation, completed endpoints and remaining writing/documentation work.

All requested follow-up is complete and verified: inclusive-set BUSCO on SOL, GO/KEGG enrichment using existing results, source-aware significant-transcript functional review and revised figures/tables. Existing DESeq2 fits, sample labels, transcript sets, sequences and conflict flags are unchanged. No search, alignment or quantification was repeated.

BUSCO: C55.0% (S48.8%,D6.2%),F27.1%,M17.8%,n129. Complete candidate recovery is partial, not a purity measurement.
GO: five result entries across four terms; no KEGG pathway passes pooled q0.05. All five GO entries are sensitive to the fixed-representative check. Report transcript-level evidence and cautious hypotheses rather than robust activated pathways.

37 figure options, PNG/PDF/SVG; all earlier full DE tables plus new BUSCO/enrichment/source-review tables. The new root report and updated Methods audit supersede the prior package's outstanding-work statements. Older original packages remain unchanged.

This revised paper collection is local. Native BUSCO results are on SOL at runs/inclusive_busco_v1_20261124. No new publication-package upload was performed. Source queries were retrieved only to verify their historical ORF version; final paper evidence includes small selected subsets and exact full-source identities.
''')
 index=[]
 for folder in ['tables','enrichment','transcript_review','busco']:
  for p in sorted((O/folder).rglob('*')):
   if p.is_file() and (p.name.endswith(('.csv','.tsv','.tsv.gz','.json.gz'))):index.append({'group':folder,'path':str(p.relative_to(O)),'bytes':p.stat().st_size,'sha256':sha(p)})
 pd.DataFrame(index).to_csv(O/'table_index.csv',index=False)
 print(json.dumps({'report':'complete','table_or_membership_files':len(index),'lost_complete_markers':len(changed),'new_full_significant_transcript_review':len(ann),'figures':37}))
if __name__=='__main__':main()
