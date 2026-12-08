"""Boundary tests for the verifier; these do not fit or validate a DESeq2 model."""
import csv
import gzip
import importlib.util
import json
import math
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parent
SOURCE = REPOSITORY / "data/expected/main"
spec = importlib.util.spec_from_file_location("verifier", REPOSITORY / "scripts/verify_portable.py")
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
tests = []


def check(name, condition):
    assert condition, name
    tests.append({"name": name, "status": "passed"})


def compare_values(left, right, **kwargs):
    return verifier.numeric_evidence(([str(i) for i in range(len(left))], left), right, **kwargs)


check("same_values_different_storage", compare_values([0.0, 4.0], [0, 4], absolute_tolerance=0, relative_tolerance=0)["passed"])
check("count_change_rejected", not compare_values([0.0, 4.0], [0, 5], absolute_tolerance=0, relative_tolerance=0)["passed"])
check("NA_to_finite_rejected", not compare_values([math.nan], [1.0])["passed"])
check("finite_to_NA_rejected", not compare_values([1.0], [math.nan])["passed"])
check("finite_to_Inf_rejected", not compare_values([1.0], [math.inf])["passed"])
check("Inf_to_finite_rejected", not compare_values([math.inf], [1.0])["passed"])
check("Inf_sign_change_rejected", not compare_values([math.inf], [-math.inf])["passed"])
check("matching_Inf_passes", compare_values([math.inf, -math.inf], [math.inf, -math.inf])["passed"])
check("length_change_rejected", not compare_values([1.0, 2.0], [1.0])["passed"])
check("tolerance_not_relaxed", not compare_values([1.0], [1.000001])["passed"])

with tempfile.TemporaryDirectory(prefix="portable_verifier_v3_", dir=None) as temporary:
    temporary = Path(temporary)
    for contrast in ("H_vs_M", "L_vs_M", "H_vs_L"):
        old = verifier.rows(SOURCE / (contrast + ".all_transcripts.tsv.gz"))
        new = []
        for row in old:
            record = {key: row[key] for key in verifier.STAT_COLUMNS}
            record.update(transcript_id=row["transcript_id"], count_filter_pass=row["tested_prefilter"],
                          significant_FDR05=row["FDR05"], test_status=row["test_status"],
                          direction=row["direction"], beta_converged=row["beta_converged"],
                          count_filter_samples_ge10=row["count_filter_samples_ge10"])
            new.append(record)
        with gzip.open(temporary / (contrast + ".tsv.gz"), "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(new[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(new)
    evidence = verifier.compare(SOURCE, temporary)
    check("all_107043_original_rows_in_portable_schema", evidence["status"] == "passed")
    path = temporary / "H_vs_M.tsv.gz"
    corrupted = verifier.rows(path)
    index = next(i for i, row in enumerate(corrupted) if row["stat"] not in ("", "NA"))
    corrupted[index]["stat"] = str(float(corrupted[index]["stat"]) + 1.0)
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(corrupted[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(corrupted)
    evidence = verifier.compare(SOURCE, temporary)
    check("altered_stat_rejected_with_named_field_and_example",
          evidence["status"] == "failed" and
          evidence["contrasts"][0]["fields"]["stat"]["finite_value_mismatches"] == 1 and
          len(evidence["contrasts"][0]["fields"]["stat"]["examples"]) == 1)

report = {"status": "passed", "scope": "Comparator tests only; no native fitting", "tests": tests}

print(json.dumps({"status": "passed", "tests": len(tests)}))
