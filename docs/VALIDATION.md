# Verification record

- 31 manuscript numerical checks pass against the checked main manuscript and revised appendix identified in SYNCHRONIZATION.md.
- 132 supplementary/reference-table checks pass. The reference Appendix C table is now the revised table; the MGM-specific checks use the updated selected-model values.
- 13 independent estimator checks pass, covering primary, three-wave, partial-correlation, selected mixed-MGM, and Delhey WLS outputs. The selected mixed-MGM repeat reproduces all exported edges exactly. Actual errors and tolerances are in outputs/validation/estimation_checks.csv.
- The portable public workflow runs from an independent directory without private respondent files or original server paths. It regenerates the aggregate statistics, 10,000-draw permutation analyses and all 11 mapped figures/assets.
- Main Figures1–5 are EPS outputs, with valid EPSF headers/bounding boxes and vector content. Figures2–5 use native Matplotlib vector export with white-background alpha pre-blending. Figure1 is converted from the supplied vector schematic source and bundled as an asset.
- The checked Word manuscript and revised appendix were rendered with the bundled LibreOffice for layout inspection. Original user documents were not overwritten.

Raw-to-clean reconstruction and all historical respondent bootstrap draws were not independently rerun. These limitations are explicit in KNOWN_ISSUES.md and DATA_AND_METHODS.md; passing numerical checks does not expand that verification scope.
