# ptcompare 0.0.1 implementation and evaluation report

Evaluation date: 2026-09-15. Run on R 4.5.2 / Windows 11 x64 with an Intel Xeon w5-3423 (24 logical processors). The C++ computation in the package is single-threaded.

## Scope of the implementation

A two-sample R API and a C++17 engine were implemented, and the work was completed through verification against exact computation for fixed trees and small adaptive trees, explanation through the representative tree and local regions, computational diagnostics, and repeated simulations. Four examples that run in RStudio are included, and the package is installed in the project library on this PC. No CRAN submission has been made.

The model is a hidden Markov Pólya tree of finite depth with three states: different, shared, and absorbing shared. Each SMC update uses the exact likelihood of the subtree, including the information from sibling branches already expanded. Split locations have a prior on a finite grid; the absorbing midpoint fixing of the old code is not adopted. Details are in the [statistical specification](../inst/STATISTICAL-SPECIFICATION.md).

In addition to the common linear transformation `transform="range"`, pooled rank coordinates `transform="rank"` were implemented. The rank transformation was added because, with shallow trees in linear coordinates, many examples spent computation and depth on divisions that represent the marginal distributions of unrelated variables, and missed the difference between the groups. The rank transformation changes the split prior and the terminal distributions on the original scale, and inference is conditional on the estimated transformation. The uncertainty of the transformation in a general fully Bayesian model is not integrated over. After the evaluation, rank was made the default for general use without `support`, and range the default when a known `support` is given. The comparisons below state both settings explicitly, and this change of default does not change the results.

### Addition of the midpoint spike (2026-10-09)

The spike-and-slab prior on split locations of Appendix A of the paper was implemented as `pt_prior(midpoint_spike = TRUE)` and made the default. The numerical results, figures and saved example outputs in this report predate this change and all come from the model equal to `midpoint_spike = FALSE`. No re-evaluation was made. The full enumeration tests were run under both settings and agreed with SMC, including the reduction, with the spike, of the number of trees with two variables, three split candidates and depth 2 from 216 to 152.

Comparing the data of example 1 (range coordinates) over 3 seeds, under both settings the posterior probability of an overall difference was 1.000, the top division was marker_B<=0.5625, 5 to 6 regions were extracted, and the run time with the spike was about 8 to 9 seconds (about 9 to 10 seconds without). For a 10-variable null and a 20-variable location difference in rank coordinates (300 observations per group), with the spike the midpoint division of the root became almost certain a posteriori, all internal nodes of the representative tree were midpoint divisions, and the run time was about 0.4 to 0.6 times as long. Under both settings the posterior probability of an overall difference varied greatly with the seed (at the default 256 particles), and no conclusion about detection performance can be drawn from these few runs.

### Addition of κ-tempered resampling (2026-10-09)

The resampling of Section 3.1 of the paper (ancestors drawn in proportion to W^κ, with weights W/a) was implemented as `pt_control(resample_power = 0.5)` and made the default. The numerical results of this report predate this change and use κ=1. The full enumeration tests agreed with SMC under no resampling, resampling at every step with κ=0.5, and resampling at every step with κ=1. No re-evaluation was made.

## Numerical correctness

For a fixed tree with 7 nodes, all 27 states of the 3 internal nodes were enumerated with independent R code, and the marginal likelihood, the overall null probability and the posterior probability of a difference at each node agreed with the C++ message passing to a tolerance of 1e-11. Several settings with different depth dependence of the transition matrix were verified.

In addition, the 216 adaptive trees with two variables, three split candidates and depth 2 were enumerated, and the distribution with all states of each tree also enumerated was used as the reference for SMC. The overall null probability, the likelihood and the posterior weights of the trees were compared both without resampling and with frequent resampling. In 48 additional runs with independent seeds, increasing the number of particles from 64 to 4,096 reduced the mean absolute error of the overall null probability from 0.00484 to 0.00077, and the mean total variation distance of the tree posterior from 0.720 to 0.099.

| Particles | Mean absolute error of the overall null probability | Mean TV distance of the tree posterior |
| ---: | ---: | ---: |
| 64 | 0.00484 | 0.720 |
| 256 | 0.00306 | 0.387 |
| 1,024 | 0.00165 | 0.194 |
| 4,096 | 0.00077 | 0.099 |

Aggregate quantities such as the overall null probability can be stable with fewer particles than the whole tree distribution. The result also shows that a stable overall probability alone does not establish that the uncertainty of the explanatory tree has been resolved. The [individual errors](results/exact-convergence.csv) and the [figure](figures/exact-convergence.png) are saved.

Group swapping, row reordering, ties and boundary points, the inverse of the linear transformation, region membership on the original scale after the rank transformation, constant columns, non-finite values, extremely narrow regions and plot generation were also tested. The summaries and plots of local effects do not consume the R random number state. Agreement with the output of the old program is not used as a verification criterion.

## Simulation settings

Range and rank were each applied to 1,220 data sets, for 2,440 fits in total. A light evaluation setting was used: 64 particles, maximum depth 6, 7 split candidates, min_node=20, and 256 points for the effect size integral, with gamma=0.3, beta=1, prune=0.3, precision=1 and eta=0.1. The regular API defaults are 256 particles, depth 8, 15 candidates and 4,096 integration points, and the performance below is not treated as an evaluation of the defaults themselves.

The base setting has 300 observations per group with independent standard normal variables. The location difference adds 0.5 to X1 of group 2, and the dispersion difference multiplies the standard deviation of X1 by 1.7. The local difference adds 1.3 to X2 of group 2 only where X1 is below the 35% point of the standard normal distribution. The correlation difference sets the correlation of X1 and X2 in group 2 to 0.8 while keeping each marginal distribution standard normal in both groups. Additional variables are independent and unrelated.

For 2 and 10 variables, 200 null data sets and 50 for each alternative were used. For 50 and 100 variables, 40 null data sets and 25 each for the local and correlation differences were used. For 10 variables, a heavy-tailed setting adding a location difference of 0.8 to a t(3) distribution and an unbalanced setting with group sizes 120 versus 600 and a location difference of 0.5 were also examined, each with 80 null and 40 alternative data sets.

The comparison methods were the unbiased U-statistic of a Gaussian MMD with common standardization and the median bandwidth, the accuracy of an rpart classifier trained on 60% of the sample and evaluated on an independent 40%, and MRS 1.3.2 for two variables (K=6, alpha=0.5, other settings at their defaults). The classifier was trained and evaluated with equal group sizes. MRS does not share exactly the same finite tree and prior specification, and the classifier is a simple baseline for comparison. This is not a comparison of the best performance of each method after exhaustive tuning.

### Discrimination

The next table gives the AUC for distinguishing alternatives from independent null validation data. An AUC of 0.5 means no discrimination, and 1 means the ranks are completely separated in the present samples.

| Dimension and difference | PT range | PT rank | MMD | Classification tree |
| --- | ---: | ---: | ---: | ---: |
| 2, location | 0.965 | 0.998 | 1.000 | 0.779 |
| 2, local | 0.964 | 1.000 | 1.000 | 0.942 |
| 10, location | 0.582 | 0.979 | 1.000 | 0.801 |
| 10, dispersion | 0.885 | 0.949 | 0.809 | 0.903 |
| 10, local | 0.683 | 1.000 | 0.989 | 0.873 |
| 10, correlation | 0.662 | 1.000 | 0.746 | 0.630 |
| 50, local | 0.464 | 1.000 | 0.938 | 0.792 |
| 50, correlation | 0.358 | 1.000 | 0.476 | 0.552 |
| 100, local | 0.332 | 1.000 | 0.934 | 0.813 |
| 100, correlation | 0.588 | 1.000 | 0.594 | 0.632 |
| 10, heavy-tailed location | 0.568 | 1.000 | 1.000 | 0.804 |
| 10, unbalanced location | 0.623 | 0.886 | 0.986 | 0.602 |

With range, discrimination became weak as the dimension increased, and rank improved it greatly. In particular, for differences only in the dependence structure and for local differences, the pooled rank coordinates made it easier for the tree to use divisions on the relevant variables. For the unbalanced location difference, the AUC of MMD was high. MRS with two variables gave an AUC of 0.998 for the location and dispersion differences and 1.000 for the local and correlation differences, and was fully competitive in low dimensions.

The 400-replicate bootstrap intervals of each AUC and the binomial 95% intervals of the decision rates are saved in the [full comparison table](results/comparison.csv). The AUCs for 50 and 100 variables are based on small samples of 25 alternatives and 20 null validation sets. An AUC of 1 or a bootstrap interval of [1,1] is the result of separation in the observed samples and does not guarantee perfect discrimination for data in general. The alternatives here are settings with clear differences.

![AUC and bootstrap intervals](figures/auc.png)

### Posterior probability thresholds and behavior under the null

With the fixed decision rule P(different)>0.95, the decision rates for rank with 10 variables were 84% for the location difference, 76% for the dispersion difference, 98% for the local difference and 100% for the correlation difference. With 100 variables they were 88% for both the local and correlation differences. These describe the behavior of a posterior probability threshold, not the power of a test at the 5% significance level.

| Null setting for rank | Exceedances of 0.95 | Exceedance rate | Binomial 95% interval of the rate |
| --- | ---: | ---: | ---: |
| Normal, 2 variables | 1/200 | 0.5% | 0.013–2.75% |
| Normal, 10 variables | 0/200 | 0% | 0–1.83% |
| Normal, 50 variables | 0/40 | 0% | 0–8.81% |
| Normal, 100 variables | 0/40 | 0% | 0–8.81% |
| t(3), 10 variables | 1/80 | 1.25% | 0.032–6.77% |
| Unbalanced, 10 variables | 1/80 | 1.25% | 0.032–6.77% |

With range there were no exceedances of 0.95 in any of these null settings, but many alternatives were also missed. A low exceedance rate under the null alone cannot be the basis for a claim of performance. The [null summary](results/posterior-threshold-null.csv) is saved separately.

For comparison, an evaluation was also made in which the threshold was set on the first half of the null replicates and the false positive rate checked on the second half. For m calibration samples, the ceil(0.95*(m+1))-th order statistic was used as the threshold for exceedance. The observed false positive rates for rank were 9/100 with 2 variables, 5/100 with 10 variables, 3/20 with 50 variables and 0/20 with 100 variables. Because of the large variation from the small numbers of calibration and validation samples, these decision rates are not interpreted as comparisons at a known 5% false positive rate. This threshold setting is for comparison within the simulation and is not offered as a p-value function of the package.

## Validity and stability of the explanations

In the local difference simulation, the overlap between the true gate X1<qnorm(0.35) and the returned regions was computed as a Jaccard coefficient under the standard normal reference distribution. Excluding the root, regions with at least 30 observations were ranked by their local posterior probability. Changing from range to rank improved the mean Jaccard of the top region from 0.255 to 0.491 with 2 variables and from 0.283 to 0.450 with 10 variables. With 100 variables it only went from 0.180 to 0.237: even when the overall difference is detected, the region responsible for it is not necessarily well explained by a single rectangle.

A reference value that picks, among the top 5 regions, the one that overlaps most with the true gate is also saved. It is an evaluation that uses knowledge of the true region, and does not mean that a user can pick the same region automatically. Both measures are recorded separately in the [local region summary](results/localization.csv).

The local difference example in RStudio uses 1,000 observations per group, with marker_B changed to Beta(5,1) only for group 2 with marker_A<0.35. For the 5 regions extracted with P(local difference)>0.9 and at least 40 observations, the true conditional log odds ratios were computed directly from the generating distribution. The estimated sign agreed in all 5 regions, and all true effects were inside the 95% credible intervals. For example, for the division at marker_A<=0.3125 in the region marker_B<=0.5625, the true effect was 2.251 against an estimate of 2.294 with interval [1.783, 2.859]. This is a single worked example, not a verification of 95% coverage in general. The [numerical table](results/example-true-effects.csv) is saved.

![Representative tree for the local difference](figures/example1-01.png)

In a stability test on the same 10-variable location difference data with 64, 256 and 1,024 particles, 6 seeds each, the overall posterior probability with range was stable at about 0.23–0.24, but the top explanatory variable was X6 rather than the true X1. Additional tests with depths 4, 6 and 8 and grids of 3, 7 and 15 did not improve detection in this example. The [stability](results/stability.csv) and [model sensitivity](results/model-sensitivity.csv) results are kept as an example where stable numbers do not guarantee a useful explanation.

In another high-dimensional RStudio example, with a location difference added to X1 among 20 variables, P(different) was 0.037 with range against 0.99986 with rank, and the top division of the representative tree under rank was X1. The thresholds for the explanation are shown in the original units. This can be referred to as one example of the advantage of rank.

Examples in which the root ancestors of the particles decrease to one or a few are common. Convergence should not be judged from the ESS alone; independent seeds, numbers of particles and coordinate transformations need to be compared. The local credible intervals are conditional on the representative tree, and the uncertainty including tree selection is not integrated over.

## Computing time and memory

Weight normalization and resampling were made linear in time, and the tallying of split candidates was changed to histograms and cumulative sums. Observation indices are shared as leaf blocks, and candidate computations are also shared while particles have the same tree. Returning the boundary arrays of all particles to R is skipped by default.

The following was measured by starting a separate Rterm process for each case, with the other evaluation processes stopped. The budget was fixed at depth 6, 7 candidates and 256 integration points, with one measurement per case. Time is for the whole of compare_pt, and memory is the Windows peak working set, which includes the R process itself, the input data, preprocessing and the result. The Rterm process doing the computation was measured, as distinct from the memory of the Rscript launcher.

| Total observations | Dimension | Particles | Coordinates | Time | Peak working set |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1,000 | 2 | 64 | rank | 0.28 s | 94 MiB |
| 1,000 | 10 | 64 | rank | 0.47 s | 92 MiB |
| 1,000 | 50 | 64 | rank | 1.44 s | 100 MiB |
| 1,000 | 100 | 64 | rank | 2.65 s | 108 MiB |
| 10,000 | 20 | 64 | rank | 1.36 s | 143 MiB |
| 50,000 | 20 | 32 | rank | 2.39 s | 171 MiB |
| 200,000 | 20 | 32 | rank | 10.56 s | 369 MiB |
| 200,000 | 20 | 32 | range | 2.37 s | 273 MiB |

For rank with 200,000 observations, the measured size of the retained C++ particle structures was about 24.5 MiB. This excludes transient allocations and memory on the R side; the working set is the guide to the total memory a user needs. This confirms that the run is feasible with 32 particles and depth 6, and does not mean that inference with that budget is adequate for every data set of 200,000 observations. In fact, in the same large benchmark with range, there were cases with a low posterior probability for a true location difference.

For the standalone computational kernels, agreement was also confirmed between the original quadratic normalization and the linear normalization, and between suffix addition and histogram cumulative sums. The measurements are in [kernels.csv](results/kernels.csv). This compares simplified computational kernels with each other and is not a speed ratio against the whole old HMPT package. No full comparison against the run time of the old package with its inconsistencies left in place was made.

The four examples were run with the RStudio default settings: the first took about 11 seconds, the second about 6.5 seconds in total, the 9 fits of the third about 28 seconds in total, and the fourth about 18 seconds in total. Other evaluation processes were running while these examples were measured, so the values are for reference. The [individual logs](results/examples.log) and the [times](results/example-times.csv) are saved.

## Scope of development

This report is a record of verification during development. The aim of the project is to implement the method of the paper with minimal modification and to provide it as an easy-to-use package. Pursuing the performance tendencies recorded here, or writing them into user documentation, is outside that scope. Details follow [AGENTS.md](../AGENTS.md). p-values, paired samples, hierarchical models at the patient level, confounding adjustment and comparisons of more than two groups are not part of the present functionality.

The final R CMD check on Windows (with the manual and vignette builds skipped) gave Status: OK, covering installation, documentation consistency, examples and all tests. 86 tests passed, with 0 failures, warnings and skips. The [check log](results/R-CMD-check.log) and the [test log](results/testthat.Rout) are saved. Checks before a CRAN submission, including Linux/macOS, R-devel and sanitizers, were left for a later stage.

## Files needed to rerun

- `evaluation/run-study.R`: range and the comparison methods. Resumes from the unfinished rows of the CSV.
- `evaluation/run-rank-study.R`: the rank comparison on the same data and seeds.
- `evaluation/run-verification.R`: comparison with full enumeration, numbers of particles and model sensitivity.
- `evaluation/check-example-effects.R`: comparison of the local example with the true effects.
- `evaluation/summarize.R`: AUC, decision rates, intervals, local measures and figure generation.
- `evaluation/run-benchmarks.ps1`: per-process time and memory measurement on Windows.
- `evaluation/render-examples.R`: runs the four examples and saves the figures and results.

The original seeds of all experiments are saved in [study.csv](results/study.csv), the corresponding rank results in [rank-study.csv](results/rank-study.csv), and the R environment in [session-info.txt](results/session-info.txt).
