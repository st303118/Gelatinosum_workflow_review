"""Audit native assembly membership; fix abundance representatives before DE joins.

This is a local reporting analysis. It does not aggregate counts, refit models,
merge annotation sets, infer genes, or modify any historical result.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import itertools
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
REPORTING = ROOT / "reporting_20261123"
DE = ROOT / "deseq2_FDR_results_20261123/raw/results"
MAP = REPORTING / "provenance/trinity_out.Trinity.fasta.gene_trans_map"
REPORT = REPORTING / "results/all_transcripts_report.tsv.gz"
NORMALIZED = REPORTING / "count_vst_pca_20261123/raw/results"
CONTRASTS = ("H_vs_M", "L_vs_M", "H_vs_L")
RESOURCES = ("inclusive", "conservative")
EXPECTED_MAP_SHA = "b30087f0aa9104847d9df3913a95c9705aa1499b960d451162fbee21fd04a678"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, rows, columns=None):
    it = iter(rows)
    first = next(it, None)
    columns = columns or (list(first) if first is not None else [])
    with (gzip.open(path, "wt", newline="") if str(path).endswith(".gz") else open(path, "w", newline="")) as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        if first is not None:
            w.writerow(first)
        w.writerows(it)


def finite(x):
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def tokens(s):
    return frozenset(x for x in s.split(";") if x)


def main():
    assert sha(MAP) == EXPECTED_MAP_SHA
    tx_group, group_members = {}, defaultdict(list)
    with open(MAP) as f:
        for line in f:
            group, tx = line.rstrip("\n").split("\t")
            assert tx not in tx_group
            # Map is authoritative; the ID prefix is an independent format check.
            assert tx.rsplit("_i", 1)[0] == group
            tx_group[tx] = group
            group_members[group].append(tx)
    assert len(tx_group) == 700854

    norm, abundance, resource_ids = {}, {}, {}
    samples = None
    for resource in RESOURCES:
        resource_ids[resource] = set()
        for row in read(NORMALIZED / resource / "normalized_counts.tsv.gz"):
            tx = row.pop("transcript_id")
            assert tx in tx_group and tx not in resource_ids[resource]
            resource_ids[resource].add(tx)
            if samples is None:
                samples = list(row)
                assert set(samples) == {"L2", "L3", "L7", "L8", "M2", "M6", "M7", "M8", "H1", "H2", "H7", "H8"}
            assert list(row) == samples
            values = tuple(float(row[s]) for s in samples)
            assert all(math.isfinite(x) and x >= 0 for x in values)
            if tx in norm:
                assert norm[tx] == values
            norm[tx] = values
            abundance[tx] = math.fsum(values) / 12
    assert len(resource_ids["inclusive"]) == 35681
    assert len(resource_ids["conservative"]) == 1363
    assert resource_ids["conservative"] <= resource_ids["inclusive"]
    candidates = resource_ids["inclusive"]
    candidate_groups = {tx_group[tx] for tx in candidates}
    assert len(candidate_groups) == 29542
    target_members = {tx for g in candidate_groups for tx in group_members[g]}

    report_ids = set()
    evidence = {}
    origin_counts = Counter()
    for row in read(REPORT):
        tx = row["transcript_id"]
        assert tx in tx_group and tx not in report_ids
        report_ids.add(tx)
        origin_counts[row["origin_class"]] += 1
        assert (row["inclusive_red_algal_member"] == "true") == (tx in candidates)
        assert (row["conservative_red_algal_member"] == "true") == (tx in resource_ids["conservative"])
        if tx in target_members:
            evidence[tx] = {key: row[key] for key in (
                "transcript_id", "length_nt", "origin_class", "reported_lineage",
                "functional_status", "compartment_evidence", "ORF_count",
                "NR_best_title", "SwissProt_best_title", "orthology_preferred_names",
                "orthology_descriptions", "KEGG_KO", "EC_numbers", "InterPro_accessions",
                "Pfam_signatures", "original_reason_codes", "original_audit_flags",
                "additional_source_conflict_flags", "integration_review_flags")}
    assert report_ids == set(tx_group)
    assert set(evidence) == target_members

    # These representatives are FIXED before opening any contrast-result table.
    resource_members, representatives, selection_receipt = {}, {}, {}
    for resource in RESOURCES:
        members = defaultdict(list)
        for tx in resource_ids[resource]:
            members[tx_group[tx]].append(tx)
        resource_members[resource] = members
        representatives[resource] = {
            g: min(ids, key=lambda tx: (-abundance[tx], -int(evidence[tx]["length_nt"]), tx))
            for g, ids in members.items()
        }
        selection_receipt[resource] = {
            "candidate_transcripts": len(resource_ids[resource]),
            "native_groups": len(members),
            "selection_performed_before_opening_contrast_tables": True,
            "selection_key": "descending all12 mean normalized count; descending length_nt; ascending transcript_id",
            "sample_columns": samples,
            "abundance_tied_top_groups": sum(sum(abundance[tx] == max(abundance[t] for t in ids) for tx in ids) > 1 for ids in members.values()),
        }
    (OUT / "representative_selection_before_statistics.json").write_text(json.dumps(selection_receipt, indent=2) + "\n")

    stats = {}
    parity = {}
    for resource in RESOURCES:
        stats[resource] = {}
        for contrast in CONTRASTS:
            rows = {r["transcript_id"]: r for r in read(DE / resource / f"{contrast}.all_transcripts.tsv.gz")}
            assert set(rows) == resource_ids[resource]
            assert all(math.isclose(float(r["all12_mean_normalized_count"]), abundance[tx], rel_tol=2e-13, abs_tol=1e-8) for tx, r in rows.items())
            for row in rows.values():
                row["rank_eligible_finite_Wald"] = finite(row["stat"])
                row["rank_eligible_finite_Wald_raw_p_available"] = finite(row["stat"]) and finite(row["pvalue"])
                # The new rank analysis retains the original count gate and Cook's exclusions.
                row["rank_eligible_primary"] = (row["tested_prefilter"] == "TRUE" and finite(row["stat"]) and finite(row["pvalue"]))
                if row["rank_eligible_primary"]:
                    assert finite(row["log2FoldChange"]) and finite(row["lfcSE"])
            stats[resource][contrast] = rows
        historical_reps = {
            g: min(ids, key=lambda tx: (-float(stats[resource]["H_vs_M"][tx]["all12_mean_normalized_count"]), -int(evidence[tx]["length_nt"]), tx))
            for g, ids in resource_members[resource].items()
        }
        differences = sorted(g for g in historical_reps if historical_reps[g] != representatives[resource][g])
        parity[resource] = {"historical_ORA_same_order_policy": True, "different_representative_groups": differences}
        assert not differences

    summaries = []
    annotation_pairs = []
    for group in sorted(candidate_groups):
        allids = sorted(group_members[group])
        inc = sorted(set(allids) & candidates)
        strict = sorted(set(allids) & resource_ids["conservative"])
        counts = Counter(evidence[t]["origin_class"] for t in allids)
        lineages = sorted({evidence[t]["reported_lineage"] for t in allids if evidence[t]["origin_class"] != "taxonomically_unresolved"})
        ko_members = [(t, tokens(evidence[t]["KEGG_KO"])) for t in inc if evidence[t]["KEGG_KO"]]
        profiles = {x[1] for x in ko_members}
        union = frozenset().union(*(x[1] for x in ko_members))
        common = frozenset.intersection(*(x[1] for x in ko_members)) if ko_members else frozenset()
        disjoint = [(a, b) for (a, ka), (b, kb) in itertools.combinations(ko_members, 2) if ka.isdisjoint(kb)]
        names = {evidence[t]["orthology_preferred_names"] for t in inc if evidence[t]["orthology_preferred_names"]}
        multi_ko = sum(len(k) > 1 for _, k in ko_members)
        if disjoint:
            functional_class = "disjoint_KO_labels_between_members_requires_review"
        elif multi_ko or len(profiles) > 1 or len(names) > 1:
            functional_class = "multifunction_or_partial_transfer_uncertain"
        elif ko_members:
            functional_class = "shared_or_single_KO_labels_not_gene_validation"
        elif names:
            functional_class = "name_only_annotation_insufficient_for_compatibility"
        else:
            functional_class = "insufficient_function_annotation"
        row = {
            "native_assembly_group": group,
            "native_group_is_validated_gene": False,
            "all_native_members": len(allids),
            "native_member_class": "singleton" if len(allids) == 1 else "multiple_transcripts",
            "inclusive_members": len(inc),
            "strict_members": len(strict),
            "additional_inclusive_uncertain_members": len(inc) - len(strict),
            "supported_alternative_lineage_members": counts["other_lineage_supported"],
            "taxonomically_unresolved_members": counts["taxonomically_unresolved"],
            "inclusive_contains_all_native_members": len(inc) == len(allids),
            "strict_contains_all_native_members": len(strict) == len(allids),
            "mixed_red_candidate_and_supported_alternative": bool(counts["other_lineage_supported"]),
            "contains_unresolved_native_members": bool(counts["taxonomically_unresolved"]),
            "reported_supported_lineages": ";".join(lineages),
            "inclusive_function_review_class": functional_class,
            "annotation_incompatibility_established": False,
            "incompatibility_assessment": "disjoint labels are a review flag, not proof of incompatible biology; domain/ORF-level validation unavailable",
            "inclusive_KO_annotated_members": len(ko_members),
            "inclusive_distinct_KO_profiles": len(profiles),
            "inclusive_disjoint_KO_member_pairs": len(disjoint),
            "inclusive_multiple_KO_transcripts": multi_ko,
            "inclusive_KO_union_for_audit_only": ";".join(sorted(union)),
            "inclusive_KO_shared_across_KO_annotated_members": ";".join(sorted(common)),
            "inclusive_distinct_preferred_name_profiles": len(names),
            "inclusive_preferred_name_profiles_for_audit": " | ".join(sorted(names)),
            "inclusive_multiple_ORF_transcripts": sum(int(evidence[t]["ORF_count"]) > 1 for t in inc),
            "inclusive_organelle_or_shared_risk_members": sum(evidence[t]["compartment_evidence"] != "unknown" for t in inc),
            "inclusive_representative": representatives["inclusive"][group],
            "strict_representative": representatives["conservative"].get(group, ""),
            "all_native_member_IDs": ";".join(allids),
            "inclusive_member_IDs": ";".join(inc),
            "strict_member_IDs": ";".join(strict),
        }
        for resource, ids in (("inclusive", inc), ("conservative", strict)):
            for contrast in CONTRASTS:
                eligible = [(t, float(stats[resource][contrast][t]["log2FoldChange"])) for t in ids if stats[resource][contrast][t]["rank_eligible_primary"]]
                effect_screen = [(t, x) for t, x in eligible if abs(x) >= 1]
                sig = [(t, x) for t, x in eligible if stats[resource][contrast][t]["FDR05"] == "TRUE"]
                prefix = f"{resource}_{contrast}"
                row[prefix + "_rank_eligible_members"] = len(eligible)
                for label, pairs in (("any_finite", eligible), ("absLFC_ge1", effect_screen), ("FDR05", sig)):
                    up = [t for t, x in pairs if x > 0]
                    down = [t for t, x in pairs if x < 0]
                    row[prefix + "_opposite_directions_" + label] = bool(up and down)
                    if label == "FDR05":
                        row[prefix + "_FDR05_up_IDs"] = ";".join(up)
                        row[prefix + "_FDR05_down_IDs"] = ";".join(down)
        summaries.append(row)
        for a, b in disjoint:
            shared_interpro = tokens(evidence[a]["InterPro_accessions"]) & tokens(evidence[b]["InterPro_accessions"])
            shared_pfam = tokens(evidence[a]["Pfam_signatures"]) & tokens(evidence[b]["Pfam_signatures"])
            annotation_pairs.append({"native_assembly_group": group, "transcript_A": a, "transcript_B": b,
                "A_KO": evidence[a]["KEGG_KO"], "B_KO": evidence[b]["KEGG_KO"],
                "A_preferred_names": evidence[a]["orthology_preferred_names"], "B_preferred_names": evidence[b]["orthology_preferred_names"],
                "A_description": evidence[a]["orthology_descriptions"], "B_description": evidence[b]["orthology_descriptions"],
                "A_InterPro": evidence[a]["InterPro_accessions"], "B_InterPro": evidence[b]["InterPro_accessions"],
                "A_Pfam": evidence[a]["Pfam_signatures"], "B_Pfam": evidence[b]["Pfam_signatures"],
                "shared_InterPro_accessions": ";".join(sorted(shared_interpro)), "shared_Pfam_signatures": ";".join(sorted(shared_pfam)),
                "saved_domain_evidence": "shared_saved_domain_despite_disjoint_KOs" if shared_interpro or shared_pfam else "no_shared_saved_domain_inconclusive_for_partial_transcripts",
                "assessment": "possible_annotation_incompatibility_or_partial_multifunction_assignment_unresolved",
                "proven_biological_incompatibility": False})
    write(OUT / "candidate_native_group_assessment.tsv.gz", summaries)
    write(OUT / "disjoint_KO_member_pairs_for_review.tsv.gz", annotation_pairs)
    group_summary = {r["native_assembly_group"]: r for r in summaries}

    # Full candidate mapping uses each representative's own annotation only.
    mapping_counts = []
    for resource in RESOURCES:
        output = []
        for tx in sorted(resource_ids[resource]):
            g = tx_group[tx]
            rep = representatives[resource][g]
            a = group_summary[g]
            row = {"transcript_id": tx, "resource": resource, "native_assembly_group": g,
                "representative_transcript_id": rep, "is_representative": tx == rep,
                "all12_mean_normalized_count": format(abundance[tx], ".17g"),
                "length_nt": evidence[tx]["length_nt"], "representative_all12_mean_normalized_count": format(abundance[rep], ".17g"),
                "representative_length_nt": evidence[rep]["length_nt"],
                "all_native_members": a["all_native_members"], "inclusive_members": a["inclusive_members"], "strict_members": a["strict_members"],
                "resource_members": len(resource_members[resource][g]),
                "resource_contains_all_native_members": len(resource_members[resource][g]) == a["all_native_members"],
                "mixed_red_candidate_and_supported_alternative": a["mixed_red_candidate_and_supported_alternative"],
                "contains_unresolved_native_members": a["contains_unresolved_native_members"],
                "origin_class": evidence[tx]["origin_class"], "representative_origin_class": evidence[rep]["origin_class"],
                "annotation_incompatibility_established": False, "group_function_review_class": a["inclusive_function_review_class"],
                "representative_own_KO": evidence[rep]["KEGG_KO"],
                "no_counts_summed": True, "no_annotations_unioned_for_testing": True,
            }
            for contrast in CONTRASTS:
                s = stats[resource][contrast][tx]
                rs = stats[resource][contrast][rep]
                for key in ("tested_prefilter", "test_status", "rank_eligible_finite_Wald", "rank_eligible_finite_Wald_raw_p_available", "rank_eligible_primary"):
                    row[contrast + "_" + key] = s[key]
                    row[contrast + "_representative_" + key] = rs[key]
                row[contrast + "_representative_eligible_keep"] = (tx == rep and rs["rank_eligible_primary"])
            output.append(row)
        write(OUT / f"{resource}.transcript_group_representative.tsv.gz", output)
        for contrast in CONTRASTS:
            rs = stats[resource][contrast]
            mapping_counts.append({"resource": resource, "contrast": contrast,
                "all_candidate_transcripts": len(output), "native_group_representatives": len(representatives[resource]),
                "all_transcript_rank_eligible_primary": sum(r["rank_eligible_primary"] for r in rs.values()),
                "all_transcript_independent_filtered_included": sum(r["rank_eligible_primary"] and r["test_status"] == "independent_filtered" for r in rs.values()),
                "all_transcript_finite_Wald_but_raw_p_unavailable_excluded": sum(r["rank_eligible_finite_Wald"] and not finite(r["pvalue"]) for r in rs.values()),
                "representative_rank_eligible_primary": sum(rs[t]["rank_eligible_primary"] for t in representatives[resource].values()),
                "representative_independent_filtered_included": sum(rs[t]["rank_eligible_primary"] and rs[t]["test_status"] == "independent_filtered" for t in representatives[resource].values()),
                "representatives_ineligible_not_replaced": sum(not rs[t]["rank_eligible_primary"] for t in representatives[resource].values())})
    write(OUT / "rank_eligibility_counts.tsv", mapping_counts)

    evidence_rows = []
    for tx in sorted(evidence):
        row = {"native_assembly_group": tx_group[tx], **evidence[tx],
            "inclusive_member": tx in resource_ids["inclusive"], "strict_member": tx in resource_ids["conservative"],
            "all12_mean_normalized_count_if_candidate": format(abundance[tx], ".17g") if tx in abundance else ""}
        evidence_rows.append(row)
    write(OUT / "all_native_members_of_candidate_groups.annotation_evidence.tsv.gz", evidence_rows)

    # Independently supplied prior group totals must agree exactly.
    old_rows = list(read(REPORTING / "expression_preparation_v2/assembly_group_audit.tsv"))
    assert len(old_rows) == len(summaries)
    for old in old_rows:
        new = group_summary[old["assembly_group_id_not_validated_gene"]]
        for oldk, newk in (("total_transcripts", "all_native_members"), ("inclusive", "inclusive_members"), ("conservative", "strict_members"), ("alternative_lineage_supported", "supported_alternative_lineage_members"), ("unresolved", "taxonomically_unresolved_members")):
            assert int(old[oldk]) == new[newk]

    summary = {"status": "passed", "scope": "all 29,542 native assembly groups containing an inclusive candidate; native map and master report close over all 700,854 transcripts",
        "native_map_transcripts": len(tx_group), "total_native_groups_in_full_map": len(group_members),
        "candidate_native_groups": len(summaries), "all_native_members_in_candidate_groups": len(target_members),
        "singleton_native_groups": sum(r["all_native_members"] == 1 for r in summaries),
        "multiple_transcript_native_groups": sum(r["all_native_members"] > 1 for r in summaries),
        "inclusive_multimember_groups": sum(r["inclusive_members"] > 1 for r in summaries),
        "strict_occupied_native_groups": len(representatives["conservative"]),
        "strict_multimember_groups": sum(r["strict_members"] > 1 for r in summaries),
        "mixed_red_candidate_and_supported_alternative_groups": sum(r["mixed_red_candidate_and_supported_alternative"] for r in summaries),
        "groups_with_unresolved_native_members": sum(r["contains_unresolved_native_members"] for r in summaries),
        "inclusive_incomplete_native_groups": sum(not r["inclusive_contains_all_native_members"] for r in summaries),
        "strict_incomplete_occupied_native_groups": sum(r["strict_members"] > 0 and not r["strict_contains_all_native_members"] for r in summaries),
        "function_review_classes": dict(Counter(r["inclusive_function_review_class"] for r in summaries)),
        "groups_with_disjoint_member_KO_labels": sum(r["inclusive_disjoint_KO_member_pairs"] > 0 for r in summaries),
        "disjoint_member_KO_pairs": len(annotation_pairs), "biological_annotation_incompatibility_proven_groups": 0,
        "opposite_effect_groups": {resource: {contrast: {label: sum(r[f"{resource}_{contrast}_opposite_directions_{label}"] for r in summaries) for label in ("any_finite", "absLFC_ge1", "FDR05")} for contrast in CONTRASTS} for resource in RESOURCES},
        "rank_eligibility": mapping_counts, "historical_ORA_representative_parity": parity,
        "representative_selection": selection_receipt,
        "all_700854_map_report_ID_closure": True, "all_resource_member_closure": True,
        "no_cross_origin_count_or_annotation_merging": True, "no_count_aggregation_or_model_refit": True,
        "current_design": "4 separate flasks per H/M/L condition; original 12 sample IDs retained; historical shared-flask statement superseded",
        "gene_level_refit_justified_by_current_evidence": False,
        "reason": "Native assembly grouping has mixed-lineage and incomplete-resource groups; annotation compatibility and genomic gene identity are unvalidated. A fixed representative sensitivity can test repeated-member influence without asserting gene identity or summing counts.",
        "input_SHA256": {str(p.relative_to(ROOT)): sha(p) for p in (MAP, REPORT, *(NORMALIZED / r / "normalized_counts.tsv.gz" for r in RESOURCES), *(DE / r / f"{c}.all_transcripts.tsv.gz" for r in RESOURCES for c in CONTRASTS))},
        "script_SHA256": sha(Path(__file__)), "created_UTC": datetime.now(timezone.utc).isoformat()}
    (OUT / "grouping_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k not in ("input_SHA256", "representative_selection", "rank_eligibility")}, indent=2))


if __name__ == "__main__":
    main()
