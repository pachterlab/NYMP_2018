# Reanalysis of the simulation benchmarks

[Reference article](https://doi.org/10.1038/s41592-018-0303-9) · [Supplementary figures](https://authors.library.caltech.edu/records/cpbyk-8yg76) · [Simulations](https://figshare.com/articles/dataset/Single_Cell_RNA-Seq_Simulations_for_Ntranos_Yi_et_al_2019/7108364)

We refitted logistic regression on transcript counts, transcript compatibility counts (TCCs) and gene counts in all three RSEM simulations. Each comprises 105 cells per group. The [plotting script](../../simulations/RSEM/R/plot_roc.R#L1) imports an external function. The [released helper](../../simulations/RSEM/R/roc_helpers.R) reproduces the final segments of the six blue curves. We cannot establish which copy generated the figures. We did not refit the other software packages.

## The final point

The denominator for sensitivity includes all perturbed genes, even those with no test. If every gene is called positive, sensitivity equals one and the false discovery proportion equals the fraction of unperturbed genes. This can serve as a reference point if labeled. The connecting segment does not describe the results of varying a p-value cutoff.

| Simulation | Perturbed genes | S3 with transcript p-values | S7 with TCC p-values | S7 sensitivity at last finite threshold |
|---|---:|---:|---:|---:|
| Experimental effects | 4,852 | 4,659 | 4,244 | 87.5% |
| Independent effects | 10,503 | 9,422 | 8,522 | 81.1% |
| Correlated effects | 5,230 | 4,277 | 3,864 | 73.9% |

[The replay](s7_endpoint.R) checks equality of every finite threshold and both coordinates before and after removing the missing-value group. [Endpoint data](checks/s7/endpoint.csv)

## The one-cell difference

The rule in [Yi’s thesis, chapter IV, pp. 98–99](https://thesis.caltech.edu/11226/19/5.16.Thesis.pdf) excludes classes with more than 90% zeros. A class observed in exactly 21 of 210 cells has 189 zeros. We changed the TCC filter from `< 189` to `<= 189` zeros and retained the [limit of 52 predictors per gene](../../simulations/RSEM/R/plot_roc.R#L61-L63). A gene can gain a test or lose one if it exceeds that limit.

The table reports the greatest sensitivity at any observed p-value threshold with at most 5% false discoveries, using the known simulated truth. This is an empirical comparison of ranked lists. It does not select a 0.05 p-value cutoff or use a Benjamini–Hochberg adjustment.

| Simulation | Classes at 21 cells | Mapping to one gene | Sensitivity, 22 cells | Sensitivity, 21 cells |
|---|---:|---:|---:|---:|
| Experimental effects | 4,091 | 3,641 | 32.79% | 33.02% |
| Independent effects | 4,008 | 3,518 | 38.68% | 38.94% |
| Correlated effects | 3,916 | 3,462 | 38.36% | 38.49% |

In the independent simulation the comparison with logistic regression on summed gene counts (29.15%) is preserved. Some individual decisions change. [Decision counts](checks/s7/decisions.csv) also give exploratory comparisons at raw and adjusted p < 0.05, separately from the plotted benchmark.

The transcript IDs in the archived quantifications agree exactly with the first 173,259 identifiers of the repository FASTA. Summing transcript counts by the corresponding release 79 gene IDs reproduces all 38,010 gene rows in every sample. Following [the original analysis](../../simulations/RSEM/R/plot_roc.R#L76-L80), a gene is perturbed if any mapped transcript is perturbed. In the correlated simulation, [60 transcript assignments](checks/s7/mapping_changes.csv) differ from the perturbation table's gene IDs. The table contains 5,224 gene IDs, of which 5,199 are present in the tested annotation. Mapping by transcript gives 5,230. [Sensitivity checks](checks/s7/metrics.csv) include the alternative labels and exclusion of nonconverged fits. Neither check reverses the direction of the cutoff effect at 5%. These are reanalyses of the deposited simulations.

## Reproduction

Run from this directory with R, dplyr, Python, pandas, NumPy and Matplotlib. The included gene-level files contain the inputs to these checks.

```sh
Rscript --vanilla ../checks.R
Rscript --vanilla s7_endpoint.R
python3 s7_summary.py
python3 s7_plot.py
```

To refit the models, also install lmtest, DESeq2 and SciPy. Save the three Figshare archives in a directory named `build` as [experimental.tar.gz](https://ndownloader.figshare.com/files/14243762), [independent.tar.gz](https://ndownloader.figshare.com/files/14243747) and [correlated.tar.gz](https://ndownloader.figshare.com/files/14243165). Run the following commands before the four above.

```sh
python3 s7_inputs.py
Rscript --vanilla s7_validate.R
for case in experimental independent correlated; do
  Rscript --vanilla s7_fit.R "$case"
  Rscript --vanilla s3_fit.R "$case"
done
```

The scripts verify the archive checksums, compute DESeq2 size factors and compare a subset of the fitted likelihood-ratio tests with the published R functions. The TCC batch files list the perturbed group first, whereas the abundance matrices list it second. Exchanging groups leaves the likelihood-ratio test unchanged. To re-create the original pipeline from scratch, the [simulation driver](../../simulations/RSEM/R/simulating_pipeline.R#L38-L43) also needs its explicit stop removed and several local paths and filenames resolved. The above commands start from deposited counts.

The simulation analysis is separate from the CD45 example. From the parent directory, [cd45.py](../cd45.py) refits the three unadjusted comparisons in one deposited set of 9,000 cells using Python, NumPy, pandas, SciPy, scikit-learn and statsmodels. [Results](../cd45.csv) reproduce the two positive controls and the negative control for this sample.
