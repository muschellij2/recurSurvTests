# Newcastle sleep-bout durations in recurrent gap-time format

Sleep-bout durations derived from
[newcastle_hypnograms](https://johnmuschelli.com/recurSurvTests/reference/newcastle_hypnograms.md),
in the long gap-time format used throughout the package (one row per
gap, the final row of each subject censored), with participant
information.

## Usage

``` r
newcastle_bouts
```

## Format

A data frame with 599 rows (571 completed bouts) and 8 columns:

- id:

  Participant number.

- episode:

  Bout number within the night.

- gap:

  Sleep-bout duration in minutes.

- status:

  1 if the bout ended in an awakening, 0 if censored.

- disorder:

  Factor: `none` (8 participants) or `disorder` (20), from the release's
  disorder indicator.

- diagnosis:

  Recorded diagnosis (free text).

- sex:

  Factor: `female` or `male`.

- age:

  Age in years at the recording.

## Source

van Hees VT, Charman S, Anderson K (2018). Newcastle polysomnography and
accelerometer data (version 1.0). Zenodo.
[doi:10.5281/zenodo.1160410](https://doi.org/10.5281/zenodo.1160410) .
License: CC BY 4.0.

## Details

Bout rules: sleep is any of N1, N2, N3 or R. The analysis window runs
from sleep onset (the first sleep epoch) to the final awakening (the end
of the last sleep epoch), so sleep-onset latency and the final wake
period are not used. An awakening is a run of at least two wake epochs
(1 minute); a single wake epoch inside sleep does not end a bout and
counts in its duration. Each bout ends in an awakening (`status = 1`).
If the recording stops less than two epochs after the last sleep epoch,
that bout is censored; otherwise a zero-length censored row closes the
history (the Wang-Chang estimators drop it). Durations are multiples of
0.5 minutes, so ties are common.

## References

van Hees VT, Sabia S, Anderson KN, et al. (2015). A novel, open access
method to assess sleep duration using a wrist-worn accelerometer. *PLOS
ONE*, 10(11), e0142533.
[doi:10.1371/journal.pone.0142533](https://doi.org/10.1371/journal.pone.0142533)
.

## See also

[newcastle_hypnograms](https://johnmuschelli.com/recurSurvTests/reference/newcastle_hypnograms.md),
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md),
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)

## Examples

``` r
head(newcastle_bouts)
#>   id episode   gap status disorder              diagnosis    sex age
#> 1  1       1  15.5      1 disorder idiopathic hypersomnia female  25
#> 2  1       2 253.0      1 disorder idiopathic hypersomnia female  25
#> 3  1       3  45.5      1 disorder idiopathic hypersomnia female  25
#> 4  1       4  24.5      1 disorder idiopathic hypersomnia female  25
#> 5  1       5  12.5      1 disorder idiopathic hypersomnia female  25
#> 6  1       6  18.0      1 disorder idiopathic hypersomnia female  25
wc_surv(newcastle_bouts, episode = "episode")[1:5, ]
#>   time     risk        dN    dLambda surv_left      surv
#> 1  0.5 28.00000 1.7839619 0.06371292 1.0000000 0.9362871
#> 2  1.0 26.21604 2.0538897 0.07834478 0.9362871 0.8629339
#> 3  1.5 24.16215 0.9978192 0.04129679 0.8629339 0.8272975
#> 4  2.0 23.16433 0.6920726 0.02987665 0.8272975 0.8025806
#> 5  2.5 22.47226 1.0916416 0.04857730 0.8025806 0.7635934
```
