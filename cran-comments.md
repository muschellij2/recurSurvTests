## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local macOS (R 4.4.0), `R CMD check --as-cran`
* win-builder (R-devel): see results e-mailed to the maintainer

## Notes for the reviewer

* Possibly misspelled words in DESCRIPTION are author names (Chang, Huang,
  Pena, Strawderman, Hollander, Sivadasan, Sankaran, Zhao, Luo) and the
  citation abbreviation "et al.", and are spelled correctly.
* Examples and tests run in well under a minute each; vignettes rebuild in
  under two minutes. Simulation code used for the accompanying manuscript
  is kept out of the package build (the source tarball is about 390 KB).
* The package includes two small data sets (`newcastle_bouts`,
  `newcastle_hypnograms`, about 34 KB compressed) derived from a CC BY 4.0
  Zenodo release (doi:10.5281/zenodo.1160410); the source is cited in their
  help pages.
