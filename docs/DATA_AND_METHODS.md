# Data and methods

## Data access and coding

Acquire these Stata files separately from World Values Survey; they are not redistributed:

| Wave | File | Country | GT | Six target items | Weight |
|---|---|---|---|---|---|
| 5 | WV5_Data_Stata_v20180912.dta | V2 | V23 | V125–V130 | V259 |
| 6 | WV6_Data_stata_v20201117.dta | V2 | V24 | V102–V107 | V258 |
| 7 | WVS_Cross-National_Wave_7_stata_v6_0.dta | B_COUNTRY | Q57 | Q58–Q63 | W_WEIGHT |

Target order: Family, Neighborhood, Know, Stranger, OtherReligion, OtherNationality. GT uses 1=trust, 2=careful; targets use 1=trust completely through 4=do not trust at all. Main network estimation retains the original item codes (all are oriented in the same direction). Data preparation removes missing trust responses and non-positive/missing weights. The historical W7 cleaner uses positive response codes; W6 and the optional W5 cleaner explicitly restrict valid category ranges. The supplied cleaned W6/W7 inputs contain only the documented valid ranges. The locked main panel has 41 countries; the three-wave panel has 25. The threshold is 50 retained respondents per country-wave, not Kish effective sample size.

```sh
python code/prepare_data.py --raw-dir /path/to/WVS --out-dir /path/to/private
Rscript code/estimate_primary.R /path/to/private /path/to/reestimated
Rscript code/estimate_three_wave.R /path/to/private /path/to/reestimated_three_wave
Rscript code/estimate_partial.R /path/to/private /path/to/reestimated_partial
Rscript code/estimate_mgm.R /path/to/private /path/to/reestimated_mgm
Rscript code/bootstrap_gt_stranger.R /path/to/private /path/to/reestimated_bootstrap
python code/verify_coverage.py --raw-dir /path/to/WVS --out-dir /path/to/coverage
```

R packages: qgraph, wCorr, Matrix, igraph, dplyr, tidyr, mgm (parallel is part of R). Install them in your own R environment. `outputs/validation/R_session.txt` records the verification environment. The main estimator uses survey-weighted polychoric correlations, a weighted-Spearman fallback on estimation errors, nearPD when needed, and EBICglasso with gamma=.5 and the retained respondent count as n. The primary/three-wave/partial scripts retain the supplied methods. The MGM script implements the author-selected revision described below.

Full-estimation commands write to a separate directory, preserving the historical derived estimates. Compare outputs by country and edge name; normalize the ordering of the two node names for the three-wave edge file. Point estimates may vary slightly across package versions.

## Figure 5 bootstrap intervals

The included 41-row interval file contains country-by-wave point estimates and percentile intervals from the supplied historical respondent bootstrap (200 replications per country-wave). Its point estimates have been checked against every corresponding primary-network edge. The original bootstrap draws were not supplied, so interval endpoints cannot be independently reconstructed from the aggregate interval file. The full 16,400 respondent-bootstrap refits were not rerun in this audit. The supplied original bootstrap algorithm uses forked `mclapply`, a fixed initial seed of 12345, and four workers; its parallel RNG behavior was not fully pinned across operating systems or R versions. Therefore exact historical interval endpoints are not promised from a fresh full run. Country-level change draws are not included, and the original script saves separate wave intervals, not a CI for the difference; the revised Appendix E.2 now correctly describes only the wave-specific intervals.

## MGM specification selected by the author

The author selected binary categorical GT plus six Gaussian numeric approximations to the four-category ordinal target items. The implementation uses `type=c("c",rep("g",6))`, `level=c(2,rep(1,6))`, pairwise interactions, EBIC gamma=.5, AND aggregation, and the LW threshold. Original observation weights are supplied directly through mgm's `weights` argument; there is no weighted resampling. Gaussian nodes are standardized (`scale=TRUE`). GT is coded original GT minus one (0=trust, 1=careful), aligned with the original targets' higher=less-trust orientation. `binarySign=TRUE` provides edge signs, and the exported adjacency uses `wadj * signs` for nonzero edges, with zero diagonal.

This model explicitly treats GT as binary but approximates the six ordinal targets as continuous. It must not be described as treating all seven items categorically or directly fitting an ordinal-link model. The `mgm` manual documents these node types, observation weights and sign handling: https://cran.rstudio.org/web/packages/mgm/refman/mgm.html . MGM interaction parameters are not partial correlations, so their absolute scale is not interchangeable with the primary GGM's edge weights. `MGM_specification.txt` records the executable settings and package version, and `MGM_category_audit.csv` records observed category counts for all 82 country-wave samples.

The old all-Gaussian, weighted-resampling MGM output is superseded and is not the MGM input in this package. The new 82 networks and all Appendix C outputs were actually recomputed. The updated model values have been synchronized with the revised Appendix C and the checked main manuscript identified in SYNCHRONIZATION.md.

## Delhey coding

To reproduce the archived results, the radius script codes GT as 0/1 and target trust as `5 - original`, retaining a 1–4 scale. It does not divide target trust by 3 to make a 0–1 scale. The author confirmed that G.2 contains a description error: the target items retain their four-point scale. GT remains the binary 0/1 dependent variable; the radius itself is a continuous country-level quantity. The supplied revised appendix contains the corrected G.2 wording; no Delhey data, coefficients or results were changed. From existing country-level WLS coefficients, the public workflow regenerates the radius comparisons and Figure G1. To independently refit the 82 weighted regressions on local private samples:

```sh
TRUST_DATA_DIR=/path/to/private python code/appendix_G_radius.py --private
```

No recipient-level data are written into the public package by this command. Respondent files remain external.

## Scope of verification

The primary 82 networks, the 75 three-wave networks, the 82 unregularized partial-correlation networks, the 82 author-selected mixed MGM networks, and 82 Delhey WLS regressions were re-estimated from the supplied cleaned data in an external temporary directory. Primary/three-wave/partial estimates agree to small numerical tolerance; the new mixed MGM was independently rerun to check reproducibility. Original raw WVS files were not supplied, so the raw-to-clean stage, initial sample totals, and full-wave coverage counts 51/59/66 were not independently re-derived. Figure D3 uses a frozen coverage CSV with those originally reported counts; the raw-data verification command above allows an independent check.

The original D1 figure's caps are the supplied normal-approximation intervals using 300 country-pair correlations. Those pairs reuse countries, so the caps should not be interpreted as independence-valid inferential confidence intervals. The package preserves the submitted graph specification and flags this limitation rather than replacing it with a new analysis.

## Main-figure EPS files

The main runner outputs `outputs/figures/Figure1.eps` through `Figure5.eps`. Figures 2–5 are regenerated from the same country-level data as the PDF/PNG previews. EPS does not support partial opacity; `eps_export.py` pre-blends partially transparent vector colors against a white background and restores the figure artists before PDF/PNG saving. This avoids rasterizing the statistical graphs. Figure1 is the original illustrative vector diagram, supplied as EPS/PDF and editable PPTX source. It is copied by the runner rather than estimated from data. Optional source conversion instructions are in `code/prepare_schematic_eps.py`; normal replication requires only the bundled EPS asset.
