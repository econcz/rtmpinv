## Submission

This is a major update of rtmpinv (3.0.1, previously 2.0.0). Version 3.0.1
implements the methodology of version 5.0.1 of the Python implementation
(pytmpinv) and requires rclsp 3.0.1: the bounds on the cells are enforced
exactly by CLSP, and the reduced model is estimated by block-coordinate
sweeps. The changes, including the breaking ones, are listed in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Checked locally with `R CMD check --as-cran --no-manual` on macOS (arm64),
  R 4.5.3, CVXR 1.9.3, S7 1.0.0, rclsp 3.0.1 (which requires
  CVXR >= 1.9.3).

## Reverse dependencies

rtmpinvi (maintained by the same author) uses `rtmpinv::tmpinv()`; it is
being updated to the 3.0.0 interface.
