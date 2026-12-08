# Calibration and conditional detectability

[Calibration figure](figures/calibration_warning.png) · [PDF](figures/calibration_warning.pdf)

**The simulations did not pass calibration. Do not interpret their candidate detection rates as validated power or as evidence that the current DE list is reliable at 5% FDR.**

The original experiment simulated 2,400 negative-binomial datasets over fixed scenarios, including nulls, different effect sizes, depth and dispersion. It reused fitted nuisance estimates, original sample factors/effective lengths and a frozen fifteen-transcript panel. `code/power.R` and `code/power_plan.as_run.json` retain the executed model and scenario definitions. `data/simulation_inputs.rds` is the exact frozen input object used by the simulations. It includes the estimated mean/dispersion vectors, normalization factors, effective lengths, metadata, panel and fixed background effects.

The generator treats those nuisance values as fixed and transcripts as independent. It does not propagate uncertainty in the nuisance estimates, Salmon allocation, transcript covariance, gene grouping or taxonomic membership. The generated counts are refiltered, renormalized and tested over the full eligible transcript family. Candidate directions and true changes are predefined rather than chosen from observed significance.

`data/trial_metrics.tsv.gz` contains all 7,200 dataset/comparison summaries; `candidate_trials.tsv.gz` contains 108,000 candidate rows. These are conditional detectability results with failed calibration, not validated power. The figure uses 100 matched known-signal datasets for original Wald and robust edgeR QL. Its rates are **not estimates of the false fraction among the real 283 transcripts**. The separate held-out voom check is provided in its own table and should not be presented as a paired benchmark with those first 100 datasets.

## Review or reproduce the checks

`code/methods.R`, `code/robustness.R` and `code/partial_null_QL.R` retain the tested alternatives. `code/variance_and_voom_tests.R` contains the controlled variance and held-out voom checks. The frozen plans in the source workflow use the original SOL paths; these are audit sources rather than a portable scheduler workflow.

A local configuration for the original null checks and power worker can be generated after reproducing the main fit:

```bash
python3 configure_reproduction.py --output-dir reproduced_checks
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
Rscript --vanilla code/robustness.R reproduced_checks/robustness.plan.json readiness
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
Rscript --vanilla code/robustness.R reproduced_checks/robustness.plan.json real
```

To repeat the first ten null datasets, add `SLURM_ARRAY_TASK_ID=0` to the environment and call the same source with mode `null`. Tasks 0–9 reproduce the original 100-null check. To repeat the original first twenty power-worker datasets, run `code/power.R reproduced_checks/power.plan.json full 0` with the same thread settings. All 120 task definitions remain in the plan. These commands run scientific fits and are not needed merely to view the results. Choose a new output directory for a rerun.

The required packages are the recorded original versions plus edgeR 4.10.7, limma 3.68.5 and statmod 1.5.2. No fresh package installation or reference download is performed by these scripts.

## Current conclusion

Re-estimating variability and the small-sample Wald approximation both contributed to excess calls under the simulation conditions. Removing dispersion shrinkage made the controlled results worse. Likelihood-ratio, robust QL and held-out voom checks did not establish a validated replacement set. Method overlap is comparative support, not confirmation of truth.

An uncertainty-aware analysis and selected-hit group sensitivity are proposed in `code/proposed_DE_analysis_NOT_RUN.json`; they have not been run or adopted. A defensible follow-up must check the complete fitting/filtering procedure under realistic negative and positive controls before making power claims. The original transcript set, labels, results and manuscript remain unchanged.
