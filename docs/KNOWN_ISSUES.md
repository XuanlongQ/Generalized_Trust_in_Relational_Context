# Verification boundaries

The identified manuscript wording/numerical mismatches have been addressed in the checked main manuscript and revised appendix identified in SYNCHRONIZATION.md. All selected numerical comparison checks pass. The following are reproducibility boundaries, not unresolved discrepancies in the reported checked numbers.

- Respondent-level WVS files are excluded. Network and regression models were independently rerun using separately supplied cleaned samples; the original .dta raw-to-clean pipeline, initial sample counts and full-wave coverage counts were not independently re-derived because the original raw files were unavailable.
- Original Figure5 bootstrap point estimates and all 41 interval records were checked. The historical 16,400 respondent-level bootstrap network refits were not repeated in full and their draws were not supplied. The original parallel bootstrap script does not guarantee bit-for-bit historical endpoints across platforms/versions. The revised E.2 correctly describes wave-specific intervals; it does not claim a saved difference-score interval.
- FigureD1 preserves the supplied nominal country-pair interval caps. The revised caption identifies them as descriptive because country pairs share countries; the primary inferential evidence uses the rerun node-label permutations.
- The selected MGM directly treats GT as binary but approximates ordinal targets as Gaussian numeric variables. The revised text makes that approximation explicit. Its signed interaction weights are not partial correlations and their absolute scale should not be equated with the primary model's scale.
- A repository DOI and an author-selected license still need to be entered when publishing; none is invented in this package.
