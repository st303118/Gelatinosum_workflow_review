# Review figures

From the repository root, run:

```bash
python3 scripts/build_review_figures.py
```

This rebuilds the three review figures from included tables without fitting a model. It requires Pillow and reportlab (versions in `requirements-figures.txt`), plus Arial on macOS or DejaVu Sans on Linux. Font paths may be set with `GEL_REVIEW_FONT` and `GEL_REVIEW_BOLD_FONT`.

Every figure is written as PDF, PNG and SVG. Read-composition categories are checked against the input-read total; the nuclear heatmap retains all fifteen candidates and all twelve libraries; the calibration figure uses only the matched known-signal comparison. Rebuilding figures does not validate biological or statistical assumptions.
