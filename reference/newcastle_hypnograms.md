# Newcastle polysomnography hypnograms

Sleep stages scored in 30-second epochs from a single-night
polysomnography (PSG) recording in each of 28 sleep-clinic patients in
Newcastle upon Tyne, UK (van Hees et al. 2015). The data are the PSG
score files of the Zenodo release (van Hees, Charman and Anderson 2018);
the accelerometer files of that release are not included.

## Usage

``` r
newcastle_hypnograms
```

## Format

A data frame with 32,694 rows and 4 columns:

- id:

  Participant number (as in the file names).

- epoch:

  Epoch number within the recording, from 1.

- time:

  Epoch start time (`POSIXct`, Europe/London).

- stage:

  Sleep stage: factor with levels `W`, `N1`, `N2`, `N3`, `R`.

## Source

van Hees VT, Charman S, Anderson K (2018). Newcastle polysomnography and
accelerometer data (version 1.0). Zenodo.
[doi:10.5281/zenodo.1160410](https://doi.org/10.5281/zenodo.1160410) .
License: CC BY 4.0.

## Details

Files were read as in the activerse PSG code: clock times after midnight
roll over to the next day, every recording has contiguous 30-second
epochs, and every recording ends at or after 03:00 and lasts more than 4
hours. No epoch is unscored. The PSG clock of participant 29 is one day
ahead of its accelerometer; this affects only the calendar date of
`time`. The scorer field of the exported files reads "Sleep Scoring
Assistant". `data-raw/newcastle/make_newcastle.R` builds this data set.

## References

van Hees VT, Sabia S, Anderson KN, et al. (2015). A novel, open access
method to assess sleep duration using a wrist-worn accelerometer. *PLOS
ONE*, 10(11), e0142533.
[doi:10.1371/journal.pone.0142533](https://doi.org/10.1371/journal.pone.0142533)
.

## See also

[newcastle_bouts](https://johnmuschelli.com/recurSurvTests/reference/newcastle_bouts.md)
