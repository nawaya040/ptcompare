# Submission comments

This is an update of ptcompare 0.1.0, which is on CRAN. Submitted version:
0.1.1.

The README shipped with 0.1.0 was written in Japanese and is shown on the
CRAN package page. 0.1.1 replaces it with an English README. The only other
changes are the version string, `NEWS.md` and the version in the heading of
`inst/STATISTICAL-SPECIFICATION.md`. No R or C++ source file, test, manual
page or vignette differs from 0.1.0.

## Test environments

* local Windows 11, R 4.5.2, Rtools45 — `R CMD check --as-cran` on 0.1.1

## R CMD check results

### local, R 4.5.2, `--as-cran` (0.1.1)

No ERRORs, no WARNINGs, 1 NOTE. The checked tarball is the one uploaded to
CRAN. The CRAN incoming feasibility check passed. Examples, tests, the
vignette and both versions of the manual were built and run.

```
* checking for future file timestamps ... NOTE
unable to verify current time
```

This is the check being unable to reach the time service from the machine it
ran on.

## Notes for the reviewer

* The package contains compiled C++ (C++17, via Rcpp). It uses no external
  libraries, writes no files and makes no network connections.
* The vignette uses `mclust` for one example data set. `mclust` is in Suggests
  and every chunk that needs it is guarded with
  `eval = requireNamespace("mclust", quietly = TRUE)`, so the vignette builds
  without it.
