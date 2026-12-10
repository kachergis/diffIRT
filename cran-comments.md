## Submission

This is an update of diffIRT 1.5 (2015). The likelihood code has been rewritten, which
makes fits 20-60x faster. Several long-standing bugs that affected estimates and standard
errors are fixed, and new functions for factor scores and model fit have been added
(see NEWS.md).

George Kachergis has been added as an author.

## Test environments

* local macOS 14.6 (aarch64), R 4.6.0, Homebrew clang with OpenMP
* TODO: win-builder (R-devel and R-release)
* TODO: R-hub (linux, windows, macos; including a build without OpenMP)

## R CMD check results

0 errors | 0 warnings | 0 notes (locally; CRAN incoming will add the usual Maintainer note)


The package uses OpenMP when it is available. Under R CMD check it uses at most two
threads.

## Reverse dependencies

There are no reverse dependencies on CRAN.
