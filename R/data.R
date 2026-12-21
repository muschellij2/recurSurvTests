#' Newcastle polysomnography hypnograms
#'
#' Sleep stages scored in 30-second epochs from a single-night
#' polysomnography (PSG) recording in each of 28 sleep-clinic patients in
#' Newcastle upon Tyne, UK (van Hees et al. 2015). The data are the PSG score
#' files of the Zenodo release (van Hees, Charman and Anderson 2018); the
#' accelerometer files of that release are not included.
#'
#' Files were read as in the activerse PSG code: clock times after midnight
#' roll over to the next day, every recording has contiguous 30-second epochs,
#' and every recording ends at or after 03:00 and lasts more than 4 hours. No
#' epoch is unscored. The PSG clock of participant 29 is one day ahead of its
#' accelerometer; this affects only the calendar date of `time`. The scorer
#' field of the exported files reads "Sleep Scoring Assistant".
#' `data-raw/newcastle/make_newcastle.R` builds this data set.
#'
#' @format A data frame with 32,694 rows and 4 columns:
#' \describe{
#'   \item{id}{Participant number (as in the file names).}
#'   \item{epoch}{Epoch number within the recording, from 1.}
#'   \item{time}{Epoch start time (`POSIXct`, Europe/London).}
#'   \item{stage}{Sleep stage: factor with levels `W`, `N1`, `N2`, `N3`, `R`.}
#' }
#' @source van Hees VT, Charman S, Anderson K (2018). Newcastle
#'   polysomnography and accelerometer data (version 1.0). Zenodo.
#'   \doi{10.5281/zenodo.1160410}. License: CC BY 4.0.
#' @references
#' van Hees VT, Sabia S, Anderson KN, et al. (2015). A novel, open access
#' method to assess sleep duration using a wrist-worn accelerometer. *PLOS
#' ONE*, 10(11), e0142533. \doi{10.1371/journal.pone.0142533}.
#' @seealso [newcastle_bouts]
"newcastle_hypnograms"

#' Newcastle sleep-bout durations in recurrent gap-time format
#'
#' Sleep-bout durations derived from [newcastle_hypnograms], in the long
#' gap-time format used throughout the package (one row per gap, the final
#' row of each subject censored), with participant information.
#'
#' Bout rules: sleep is any of N1, N2, N3 or R. The analysis window runs from
#' sleep onset (the first sleep epoch) to the final awakening (the end of the
#' last sleep epoch), so sleep-onset latency and the final wake period are
#' not used. An awakening is a run of at least two wake epochs (1 minute); a
#' single wake epoch inside sleep does not end a bout and counts in its
#' duration. Each bout ends in an awakening (`status = 1`). If the recording
#' stops less than two epochs after the last sleep epoch, that bout is
#' censored; otherwise a zero-length censored row closes the history (the
#' Wang-Chang estimators drop it). Durations are multiples of 0.5 minutes, so
#' ties are common.
#'
#' @format A data frame with 599 rows (571 completed bouts) and 8 columns:
#' \describe{
#'   \item{id}{Participant number.}
#'   \item{episode}{Bout number within the night.}
#'   \item{gap}{Sleep-bout duration in minutes.}
#'   \item{status}{1 if the bout ended in an awakening, 0 if censored.}
#'   \item{disorder}{Factor: `none` (8 participants) or `disorder` (20), from
#'     the release's disorder indicator.}
#'   \item{diagnosis}{Recorded diagnosis (free text).}
#'   \item{sex}{Factor: `female` or `male`.}
#'   \item{age}{Age in years at the recording.}
#' }
#' @source van Hees VT, Charman S, Anderson K (2018). Newcastle
#'   polysomnography and accelerometer data (version 1.0). Zenodo.
#'   \doi{10.5281/zenodo.1160410}. License: CC BY 4.0.
#' @references
#' van Hees VT, Sabia S, Anderson KN, et al. (2015). A novel, open access
#' method to assess sleep duration using a wrist-worn accelerometer. *PLOS
#' ONE*, 10(11), e0142533. \doi{10.1371/journal.pone.0142533}.
#' @examples
#' head(newcastle_bouts)
#' wc_surv(newcastle_bouts, episode = "episode")[1:5, ]
#' @seealso [newcastle_hypnograms], [wc_surv()], [wc_logrank()]
"newcastle_bouts"
