## Submission

This is a major update of rtmpinv (3.1.0; the version on CRAN is 2.0.0, and
versions 3.0.0 and 3.0.1 were not submitted). Version 3.1.0 implements the
methodology of version 5.1.0 of the Python implementation (pytmpinv) and
requires rclsp (>= 3.1.0), which was submitted first: the bounds on the
cells are enforced exactly by CLSP, and the reduced model is estimated by
block-coordinate sweeps with a per-cell stopping rule. The changes,
including the breaking ones, are listed in NEWS.md under 3.0.0, 3.0.1 and
3.1.0.

## R CMD check results

0 errors | 0 warnings | 0 notes (locally)

* Checked locally with `R CMD check --as-cran`, including the PDF manual,
  on macOS (arm64), R 4.5.3, rclsp 3.1.0, CVXR 1.9.3, S7 1.0.0,
  highs 1.15.1.2.
* The test suite also passes with R 4.5.3 on Windows 11 and on Linux
  (aarch64).
* The incoming pre-tests are expected to show one NOTE, "Possibly
  misspelled words in DESCRIPTION: Bolotov": it is the author's surname in
  the method reference, which is new in the Description of this version.

## Reverse dependencies

rtmpinvi (maintained by the same author) imports rtmpinv.

* The CRAN version rtmpinvi 2.0.0 was checked with `R CMD check --as-cran`
  against rtmpinv 3.1.0 and rclsp 3.1.0. Its examples and tests pass; the
  only WARNING is the expected "Insufficient package version" for an
  unchanged version.
* rtmpinvi 3.1.0 will be submitted after rtmpinv 3.1.0 is accepted.
