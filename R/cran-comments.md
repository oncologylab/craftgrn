## Submission

Update of craftgrn to 0.2.6. 0.2.0 (submitted 2026-12-11) rewrote the
package: it predicts transcription factor binding sites with pre-trained
per-transcription-factor gradient boosting models (module 1 of CraftGRN);
the former topic-modelling functions were removed and no CRAN package depends
on craftgrn. 0.2.1-0.2.3 update the model registry and the model files (new
Zenodo version), serve DNase input by the cross-input rule and align the
default local tuning grid with the shipped models. 0.2.4 adds optional
AlphaGenome 2 scores (only with a user API key; Python via reticulate,
Suggests) and a 'source' output column; 0.2.5 trains several TFs in one call,
adds supported_tfs() and TF-name checks; 0.2.6 keeps SMAD2 and LRRFIP1 as
supported TFs. Model files are unchanged.

Pre-trained model files (CC BY 4.0) are not shipped in the tarball. They are
downloaded on first use from Zenodo (doi:10.5281/zenodo.25209877), checked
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
