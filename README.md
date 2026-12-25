# Replication materials

## Overview
This project is the official implementation of:
> **Generalized Trust in Relational Context: Structural Correspondence and Localized Change across 41 Countries**  
> Xuanlong QIN
> *International Journal of Public Opinion Research*

**Author Notes**

Basically, I wrote the code for one country, and use AI extend the approach to all 41 countrites.

During the publication process, I used AI (mainly GPT Astra-6.3) to help me organize the whole code. The code structure looked pretty good, and the instructions were also quite clear. Thus, I used this version as the final one. However, I still feel frustrated because the powerful AI almost replaced the coding work, which I used to find quite interesting.

Anyway, the method is not complicated, if you can't read it, then you can let AI to help you, just feed the code to AI. 


## Quick replication (no respondent data)

Use Python 3.12 and install the dependencies in `requirements.txt` in a virtual environment:

```sh
python -m pip install -r requirements.txt
python run_replication.py --permutations
```

This runs all aggregate analyses, both 10,000-draw node-label permutation procedures, and all 11 figures cited in the final manuscript/supplement. Omitting `--permutations` skips Appendix C/F permutation reruns; their included outputs are frozen results from the verification run. Run from any directory; paths resolve relative to the package. Outputs are written only under `outputs/`. No cluster, `srun`, or author-specific path is required.

## Contents

- `code/`: the selected analysis and final-figure scripts; no superseded figure variants.
- `data/derived/`: country-level edge weights, regression coefficients, sample counts, and bootstrap intervals. These are aggregate estimates, not respondent records.
- `outputs/figures/`: Figures 1–5, D1–D3, E1, F1, G1, with the same numbering as the final manuscript. Main Figures 1–5 are exported as vector EPS files (`Figure1.eps` through `Figure5.eps`). PDF/PNG previews are also retained. Supplementary figures use PDF/PNG. EPS alpha is pre-blended against white to preserve the appearance of semi-transparent chart elements.
- `outputs/tables/`: regenerated statistical tables and diagnostic support data.
- `outputs/validation/`: exact recomputed values and explicit manuscript comparison results.
- `reference/`: the submitted main-figure vector files and exact table text extracted from the final Word files, kept read-only for comparison. Figure 1 is illustrative; its editable PowerPoint and PDF are supplied, rather than an invented empirical reconstruction.
- `docs/FIGURE_MAP.csv`: one-to-one mapping of manuscript figures, scripts, inputs, and output files.
- `docs/DATA_AND_METHODS.md`: inputs, coding, optional respondent-level workflow, and limitations.

`Table1_edge_stats_21` in older folders was an intermediate data table, **not** final manuscript Table 1. Here `edge_changes_21.csv` supports Figure 3; final manuscript Table 1 is the conceptual research-question/hypothesis table in `reference/tables/Table1.csv`. Final manuscript Table 2 is supported by `Table2_GT_edges.csv` and `Table2_scope.csv`.

## Full estimation with separately obtained WVS files

Respondent-level WVS data are excluded at the author's request. Follow `docs/DATA_AND_METHODS.md` to prepare private inputs and re-estimate networks. The public quick run intentionally uses frozen country-level estimates so that figures and tests can be verified without redistributing respondent records. Bootstrap interval provenance and its reproducibility limits are documented explicitly.

If you want to use the original data, please download WVS data on the official website directly.
