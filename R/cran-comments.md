## Submission

Update of craftgrn from 0.1.7 to 0.2.0. The package has been rewritten:
it now predicts transcription factor binding sites with pre-trained
per-transcription-factor gradient boosting models (module 1 of CraftGRN).
The former topic-modelling functions were removed; no CRAN package depends
on craftgrn.

Pre-trained model files (CC BY 4.0) are not shipped in the tarball. They are
downloaded on first use from Zenodo (doi:10.5281/zenodo.25076872), checked
by sha256 and cached in tools::R_user_dir("craftgrn", "cache"). Examples and
tests do not download anything.

## Test environments

* Local Ubuntu 24.04, R release (R CMD check --as-cran)
* ubuntu-latest, macos-latest, windows-latest (R release, GitHub-hosted runners)

## R CMD check results

0 errors | 0 warnings | 0 notes from the package.

The local check shows two notes caused by the check machine only: the
non-portable flag -mno-omit-leaf-frame-pointer comes from the system R
configuration (Makeconf), and HTML Tidy is not installed.
