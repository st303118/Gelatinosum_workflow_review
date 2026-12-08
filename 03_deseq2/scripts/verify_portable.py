"""Compare each portable model result with the unchanged original result tables."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

STAT_COLUMNS = (
    "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
    "all12_mean_normalized_count", "dispersion", "max_Cooks",
    "mean_normalized_A", "mean_normalized_B", "Wald95_log2FC_low", "Wald95_log2FC_high",
)


def rows(path):
    with gzip.open(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def value(text):
    return float(text) if text not in ("", "NA", "NaN", "nan") else math.nan


def truth(text):
    if text.lower() not in ("true", "false", "1", "0"):
        raise ValueError("Unexpected logical value: " + repr(text))
    return text.lower() in ("true", "1")


def numeric_evidence(old, new, absolute_tolerance=1e-10, relative_tolerance=1e-8):
    """Missingness, finite masks and infinite signs are compared before finite values."""
    result = {"same_length": len(old[0]) == len(old[1]) == len(new), "absolute_tolerance": absolute_tolerance, "relative_tolerance": relative_tolerance,
              "values_compared": 0, "missing_mask_mismatches": 0, "finite_mask_mismatches": 0,
              "infinity_sign_mismatches": 0, "finite_value_mismatches": 0,
              "maximum_absolute_difference": 0.0, "examples": []}
    for identifier, x, y in zip(old[0], old[1], new):
        missing_mismatch = math.isnan(x) != math.isnan(y)
        finite_mismatch = math.isfinite(x) != math.isfinite(y)
        infinity_sign_mismatch = math.isinf(x) and math.isinf(y) and x != y
        result["missing_mask_mismatches"] += int(missing_mismatch)
        result["finite_mask_mismatches"] += int(finite_mismatch)
        result["infinity_sign_mismatches"] += int(infinity_sign_mismatch)
        bad = missing_mismatch or finite_mismatch or infinity_sign_mismatch
        if math.isfinite(x) and math.isfinite(y):
            result["values_compared"] += 1
            delta = abs(x - y)
            result["maximum_absolute_difference"] = max(result["maximum_absolute_difference"], delta)
            exceeds = delta > absolute_tolerance + relative_tolerance * max(abs(x), abs(y))
            result["finite_value_mismatches"] += int(exceeds)
            bad = bad or exceeds
        if bad and len(result["examples"]) < 10:
            result["examples"].append({"transcript_id": identifier, "original": str(x), "portable": str(y)})
    result["passed"] = result["same_length"] and not any(result[k] for k in (
        "missing_mask_mismatches", "finite_mask_mismatches", "infinity_sign_mismatches", "finite_value_mismatches"))
    return result


def exact_evidence(old, new):
    mismatches = [index for index, (x, y) in enumerate(zip(old, new)) if x != y]
    return {"passed": len(old) == len(new) and not mismatches,
            "mismatches": len(mismatches), "first_mismatching_positions": mismatches[:10]}


def compare(original, portable):
    report = {"status": "collecting", "scope": "Portable main-set outputs versus unchanged original tables",
              "contrasts": [], "original_results_modified": False}
    unique = set()
    for contrast, expected in (("H_vs_M", 161), ("L_vs_M", 37), ("H_vs_L", 144)):
        old = rows(original / (contrast + ".all_transcripts.tsv.gz"))
        new = rows(portable / (contrast + ".tsv.gz"))
        identifiers = [r["transcript_id"] for r in old]
        order = [r["transcript_id"] for r in new]
        item = {"contrast": contrast, "rows_original": len(old), "rows_portable": len(new),
                "row_count_passed": len(old) == len(new) == 35681,
                "transcript_order_passed": identifiers == order, "fields": {}}
        if item["row_count_passed"] and item["transcript_order_passed"]:
            for key in STAT_COLUMNS:
                item["fields"][key] = numeric_evidence(
                    (identifiers, [value(r[key]) for r in old]), [value(r[key]) for r in new])
            item["fields"]["count_filter_samples_ge10"] = numeric_evidence(
                (identifiers, [value(r["count_filter_samples_ge10"]) for r in old]),
                [value(r["count_filter_samples_ge10"]) for r in new], 0, 0)
            for left, right in (("tested_prefilter", "count_filter_pass"), ("FDR05", "significant_FDR05"),
                                ("beta_converged", "beta_converged")):
                convert = lambda s: None if s in ("", "NA") else truth(s)
                item["fields"][left] = exact_evidence([convert(r[left]) for r in old], [convert(r[right]) for r in new])
            for key in ("test_status", "direction"):
                item["fields"][key] = exact_evidence([r[key] for r in old], [r[key] for r in new])
            significant = [r["transcript_id"] for r in new if truth(r["significant_FDR05"])]
            item["significant"] = len(significant)
            item["expected_significant"] = expected
            item["significant_count_passed"] = len(significant) == expected
            unique.update(significant)
        item["passed"] = (item["row_count_passed"] and item["transcript_order_passed"]
                          and item.get("significant_count_passed", False)
                          and all(v["passed"] for v in item["fields"].values()))
        report["contrasts"].append(item)
    report["unique_significant"] = len(unique)
    report["unique_significant_count_passed"] = len(unique) == 283
    report["status"] = "passed" if report["unique_significant_count_passed"] and all(
        r["passed"] for r in report["contrasts"]) else "failed"
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("original", type=Path)
    parser.add_argument("portable", type=Path)
    parser.add_argument("receipt", type=Path)
    arguments = parser.parse_args()
    if arguments.receipt.exists():
        raise FileExistsError(arguments.receipt)
    try:
        evidence = compare(arguments.original, arguments.portable)
    except Exception as error:
        evidence = {"status": "failed", "error": str(error), "original_results_modified": False}
    arguments.receipt.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": evidence["status"], "receipt": str(arguments.receipt)}))
    raise SystemExit(0 if evidence["status"] == "passed" else 1)
