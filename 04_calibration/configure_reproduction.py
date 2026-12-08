"""Make local-path plans for unchanged audit sources. This does not execute R."""
from pathlib import Path
import argparse,json,hashlib
p=argparse.ArgumentParser();p.add_argument('--output-dir',required=True);p.add_argument('--fitted-model');a=p.parse_args();here=Path(__file__).resolve().parent;repo=here.parent
fit=Path(a.fitted_model).resolve() if a.fitted_model else repo/'03_deseq2/results/main/DESeq2_fitted_model.rds'
if not fit.is_file():raise SystemExit('First reproduce the main fit, or provide --fitted-model with its saved RDS.')
out=Path(a.output_dir).resolve()
if out.exists():raise SystemExit('Choose a new output directory; prior outputs are preserved.')
refs=[fit,here/'data/simulation_inputs.rds',here/'code/methods.R',repo/'03_deseq2/data/rhodophyta/samples.tsv']
for r in refs:
 if not r.is_file():raise SystemExit('Missing input: '+str(r))
out.mkdir();sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
plan=dict(schema='portable_review_plan_v1',run_root=str(out),readiness_run=str(out/'readiness'),readiness_completion=str(out/'readiness/completion.json'),original_fitted_rds=str(fit),metadata=str(refs[3]),simulation_inputs=str(refs[1]),methods_source=str(refs[2]),input_refs=[dict(path=str(r),sha256=sha(r)) for r in refs],preservation='Original results untouched; new review outputs only',warning='Conditional controls. No validated power or FDR claim.')
(out/'robustness.plan.json').write_text(json.dumps(plan,indent=2)+'\n')
power=json.load(open(here/'code/power_plan.as_run.json'));power.update(simulation_inputs=str(refs[1]),full_run=str(out/'power'),pilot_run=str(out/'power_pilot'),prepare_run=str(out/'frozen_input_already_supplied'),original_fitted_rds=str(fit),metadata=str(refs[3]));(out/'power.plan.json').write_text(json.dumps(power,indent=2)+'\n')
print('Wrote two plans. No R code or scientific fit has run.')
