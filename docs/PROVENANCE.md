# Provenance and selection

Sources: the supplied `Downloads/submission`, `Downloads/revisions`, the supplied `kuz8s-osfstorage-archive.zip` (MGM files only), and final `R&R/2nd/Revision_r2_clean.docx`, ` Supplementary (online).docx`, and its `figures` directory.

Initially preserved historical country-level estimates; changed author-specific paths to package-relative paths and explicit input/output arguments. Corrected figure/appendix numbering and moved all generated output under `outputs/`. Corrected country-region metadata to match the final Figure 5 mapping; no primary numerical estimates changed during the metadata correction. Recovered MGM source/output files rather than fabricating missing results. Recomputed scope and cross-estimator agreement directly from country-level edges. The added statistics and verification scripts are package-organization/validation work, not a replacement empirical model.

Excluded: respondent records, nested archives, server logs, RDS bootstrap objects from removed analyses, previous Pearson-network main results, old CV/regional/exploratory figures, old Figure 6–8 numbering, the deleted B5 edge-shuffling test, unused Appendix C figures, the extra radius dumbbell figure, draft manuscripts, response letters, LaTeX build products, temporary previews, and OS metadata. The partial-correlation edge file is retained because final Appendix G2 explicitly uses it; the superseded Appendix F full-network/equal-N analyses are excluded.

The final manuscript's Table 1 is conceptual text; Table A1 includes initial sample counts unavailable from the locked cleaned files. These are copied as clearly identified manuscript reference tables, not falsely labeled independently recomputed results.

## Author-directed mixed-MGM revision

Following the audit, the author selected binary GT plus six numeric approximations to the ordinal targets. `estimate_mgm.R` was replaced with that explicit model, direct observation weights and signed adjacency, all 82 networks were rerun, and both MGM derived CSVs and Appendix C outputs were replaced by the new results. The old Gaussian-only MGM estimates are excluded from this release. Original primary and Delhey estimates are unchanged. The author confirmed that G.2's target-item 0–1 statement is a wording error; the revised appendix contains corrected text without rescaling the analysis.

## EPS and checked-text release

The final-folder manuscript was re-read. Residual precision and method descriptions were corrected in a separately saved checked copy; their exact scope is recorded in SYNCHRONIZATION.md. The revised appendix was re-read and its C table became the new reference. Validation targets were updated to these concrete checked documents, without changing analytical estimates. Native EPS export was added for main Figures2–5; an EPS version of the original Figure1 vector source was bundled. Old submitted EPS variants for Figures2–5 and superseded replacement-note files were removed. No respondent records or original manuscript DOCX files are packaged.
