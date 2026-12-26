# Corrections to Supplementary Figures 3, 4 and 7

Vasilis Ntranos, Lynn Yi, Páll Melsted and Lior Pachter, [*A discriminative learning approach to differential expression analysis for single-cell RNA-seq*](https://doi.org/10.1038/s41592-018-0303-9), *Nature Methods* **16**, 163–166 (2019).

**Supplementary Figures 3 and 7.** The [curve calculation](../simulations/RSEM/R/roc_helpers.R#L4-L14) puts genes with missing p-values in a final group and counts them all as discoveries. This produces a point at 100% sensitivity that corresponds to no p-value threshold. For example, when we reanalyzed Supplementary Figure 7c with the original filter, only 8,522 of the 10,503 perturbed genes had a p-value. With that filter the curve should end at 81.1% sensitivity. Removing the final segment leaves all points at finite thresholds unchanged, including the comparisons in the enlarged panels.

**Supplementary Figure 7.** The [transcript compatibility count filter](../simulations/RSEM/R/tcc.R#L75-L83) required expression in at least 22 of 210 cells. The [transcript filter](../simulations/RSEM/R/transcripts.R#L28-L41) retained features expressed in exactly 21 cells, corresponding to 90% zeros. Applying the same rule to both slightly improves sensitivity in all three simulations. At an observed false discovery proportion of at most 5%, the increases range from 0.13 to 0.26 percentage points.

**Captions.** Supplementary Figure 3 shows two variants of logistic regression. The third, using transcript compatibility counts, appears in Supplementary Figure 7. The captions for Supplementary Figures 4 and 7 should refer to Supplementary Figure 3 in place of Supplementary Figure 2.

[Reanalysis of the six logistic regression curves](S3_S7_reanalysis.pdf) · [Data, code and reproduction notes](reanalysis/README.md)
