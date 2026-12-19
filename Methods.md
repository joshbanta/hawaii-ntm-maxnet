# Study methods and output guide

[Repository overview](README.md) · [Model results](Model_results.md) · [Diagnostics](Diagnostics.md)

## Sampling locations and species records

The source table contains 2,748 georeferenced environmental sample records at 1,099 distinct locations. Clinical records are excluded. For each sample, the extraction checks all six taxonomic identification fields and counts a species once even if it appears in multiple fields. One spelling variant of *M. abscessus* is standardized. The four species together occur at 262 distinct locations. Counts for individual species overlap at sites with multiple detections.

Separate samples from the same location remain in the input files. The model driver retains at most one occurrence per environmental raster cell for each species and excludes locations outside the grid or lacking complete predictor values. Both scenarios retained 88, 85, 72 and 32 cells for *M. abscessus*, *M. chelonae*, *M. chimaera* and *M. gordonae*, respectively.

## Sampling effort and background

All 1,099 georeferenced environmental sampling locations contributed to the initial sampling frame, including 588 with no NTM detections. At 357 sites both positive and negative records occurred, and 154 sites had only positive records. A nondetection does not establish biological absence.

One location was outside the predictor grid, 421 were additional locations in previously represented cells and 85 lacked complete predictor values. The centers of the remaining 592 cells defined the Gaussian kernel density estimate of sampling effort. The background driver uses automatically determined bandwidths on the two projected axes and seed 123. It samples eligible cells without replacement, excluding retained sampling cells. The same 10,000 sampled background points were used for all eight models. This adjustment may leave residual associations between sampling accessibility and built-environment variables.

## Predictor selection and model evaluation

The candidate screen considered pairwise Pearson correlations (absolute r above 0.70), ecological relevance and iterative VIF screening with a threshold of 10. BIO7 was excluded from the combined set and omitted from the climate-only set to keep climate predictors comparable. Both scenarios use BIO1, BIO3, BIO4, BIO12 and BIO15. The combined scenario adds ten SPECTRE variables. See [selection notes](Predictors.md).

After selection, each retained predictor was regressed on the other predictors using values at the background points. Its VIF was calculated as 1 / (1 − R²). This verification uses the retained set only. It cannot reconstruct the initial elimination sequence.

Candidate feature sets were L, LQ, H, LQH, LQHP and LQHPT. L denotes linear, Q quadratic, H hinge, P product and T threshold features. Regularization multipliers ranged from 1 to 5 in integer steps. Selection minimized mean training ΔAICc over four geographic blocks. Each block was withheld once. Each selected model was refitted using all retained occurrences and projected using the complementary log-log transformation.

Each validation fold used 8–22 withheld presences and 10,000 pooled background points. The classification threshold maximized training sensitivity plus specificity. Predictions strictly above it were classified as positive. TSS equals sensitivity plus specificity minus one. Kappa is sensitive to the highly unequal class frequencies. Background points represent comparison environments and are not confirmed absences.

Figure 2 uses the 10th percentile of full-model training-presence predictions. Table 3 uses separate shared Jenks class boundaries. The results file provides both area summaries. The single-predictor test gains are averages over evaluable folds. The Figure 3 plotting log reported excluded plotting rows without distinguishing missing values from axis limits.

## Manuscript crosswalk

| Manuscript | Analysis output |
| --- | --- |
| Tables 1–3 | Fold means, test gains and Jenks areas |
| Figures 1–3 | Map panels, full-data suitable area and single-predictor curves |
| Tables S1–S4 | Predictor decisions, occurrence filtering, selected tuning settings and block sizes |
| Tables S5–S6 | AUC, COR, Kappa and TSS summaries from the spatial validation outputs |
| Table S7 | Predictor inventory, internally labeled S6 |
| Tables S8A–B | Final VIF tables, internally labeled S9A–B |
| Figures S1–S2 | Separate land-filtered occurrence map and environmental panels |

The internally labeled S7 fold-area summary is distinct from the full-data area estimates in Figure 2.
