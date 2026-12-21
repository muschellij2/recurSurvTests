# Build newcastle_hypnograms and newcastle_bouts from the Newcastle PSG data.
#
# Source: van Hees VT, Charman S, Anderson K (2018). Newcastle polysomnography
# and accelerometer data (version 1.0). Zenodo. doi:10.5281/zenodo.1160410.
# License CC BY 4.0. Protocol: van Hees et al. (2015), PLOS ONE 10(11):
# e0142533, doi:10.1371/journal.pone.0142533.
# Only the 28 PSG score files (psg/mecsleepNN_psg.txt) and
# participants_info.csv are used; the accelerometer files are not.
#
# Reading follows the activerse_paper PSG code (R/psg_utils.R, read_psg()):
# - the table starts at the "Sleep Stage" header row (tab-separated, CRLF);
# - clock times after midnight roll over to the next day (a time earlier
#   than the first epoch's time is on the next date);
# - MECSLEEP29's PSG clock is one day ahead of its accelerometer (date only;
#   it does not change epoch order or bout lengths, so no change is needed
#   here);
# - a recording is valid if it ends at or after 03:00 and lasts more than
#   4 hours (all 28 are; checked below);
# - unscored epochs would be dropped (there are none; checked below).
# The accelerometer-only fixes in that code (wear limits for MECSLEEP14 and
# MECSLEEP28, padding for MECSLEEP23) do not apply to the hypnograms.
#
# Bout rules (decided 2026-12-21):
# - sleep = N1, N2, N3 or R; wake = W;
# - analysis window: sleep onset (first sleep epoch) to final awakening (end
#   of the last sleep epoch); sleep-onset latency and the final wake period
#   are not used;
# - an awakening is a run of at least 2 consecutive wake epochs (1 minute);
#   a single wake epoch inside sleep does not end a sleep bout and counts in
#   its duration;
# - gaps are sleep-bout durations in minutes; each bout ends in an awakening
#   (status 1). The last bout ends at the final awakening; if the recording
#   stops before 2 wake epochs follow it, that bout is censored (status 0).
#   Otherwise a zero-length censored row closes the history (the package's
#   long format needs a final censored row; Wang-Chang estimators drop it).
#
# Usage (from the package root):
#   Rscript data-raw/newcastle/make_newcastle.R [path to dataset_psgnewcastle2015_v1.0]
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else
  "~/Downloads/dataset_psgnewcastle2015_v1.0"
src <- path.expand(src)
psg_files <- sort(list.files(file.path(src, "psg"), "^mecsleep\\d+_psg\\.txt$",
                             full.names = TRUE))
stopifnot(length(psg_files) == 28L)
min_wake_epochs <- 2L
epoch_min <- 0.5

read_hypnogram <- function(f) {
  x <- sub("\r$", "", readLines(f, warn = FALSE))
  rec_date <- sub("^Recording Date:\t", "", grep("^Recording Date:", x, value = TRUE))
  h <- grep("^Sleep Stage\t", x)
  stopifnot(length(h) == 1L)
  t <- utils::read.delim(text = x[h:length(x)], stringsAsFactors = FALSE,
                         check.names = FALSE)
  stopifnot(all(t[["Duration[s]"]] == 30))
  # Clock times, rolling over at midnight (as in activerse read_psg())
  hms <- as.difftime(t[["Time [hh:mm:ss]"]], format = "%H:%M:%S")
  secs <- as.numeric(hms, units = "secs")
  day <- cumsum(c(0, diff(secs) < 0))
  stopifnot(all(day <= 1))
  start <- as.POSIXct(rec_date, format = "%d/%m/%Y", tz = "Europe/London")
  time <- start + secs + 86400 * day
  # Contiguous 30-second epochs
  stopifnot(all(as.numeric(diff(time), units = "secs") == 30))
  data.frame(id = as.integer(sub("mecsleep(\\d+)_psg\\.txt", "\\1", basename(f))),
             epoch = seq_len(nrow(t)), time = time, stage = t[[1]],
             stringsAsFactors = FALSE)
}

hyp <- do.call(rbind, lapply(psg_files, read_hypnogram))
stopifnot(all(hyp$stage %in% c("W", "N1", "N2", "N3", "R")))  # no unscored
# Validity rule from activerse read_psg(): ends at or after 03:00 and > 4 h
valid <- vapply(split(hyp, hyp$id), function(z) {
  end_hour <- as.integer(format(z$time[nrow(z)], "%H"))
  end_hour >= 3 && end_hour < 17 && nrow(z) / 120 > 4
}, logical(1))
stopifnot(all(valid))

info <- utils::read.csv(file.path(src, "participants_info.csv"),
                        stringsAsFactors = FALSE, check.names = FALSE)
names(info) <- c("id", "diagnosis", "disorder", "sex", "age")
info$diagnosis <- trimws(info$diagnosis)
stopifnot(setequal(info$id, unique(hyp$id)))

hyp$stage <- factor(hyp$stage, levels = c("W", "N1", "N2", "N3", "R"))
newcastle_hypnograms <- hyp[, c("id", "epoch", "time", "stage")]
rownames(newcastle_hypnograms) <- NULL

make_bouts <- function(z) {
  s <- z$stage != "W"
  on <- which(s)
  first <- min(on)
  last <- max(on)
  w <- s[first:last]
  r <- rle(w)
  # Wake runs shorter than min_wake_epochs inside the window join the sleep
  # bout around them
  r$values[!r$values & r$lengths < min_wake_epochs] <- TRUE
  r <- rle(inverse.rle(r))
  len <- r$lengths[r$values] * epoch_min
  k <- length(len)
  trailing_wake <- nrow(z) - last
  last_event <- trailing_wake >= min_wake_epochs
  status <- c(rep(1L, k - 1L), as.integer(last_event))
  gap <- len
  if (last_event) {
    gap <- c(gap, 0)
    status <- c(status, 0L)
  }
  data.frame(id = z$id[1], episode = seq_along(gap), gap = gap, status = status)
}
bouts <- do.call(rbind, lapply(split(newcastle_hypnograms, newcastle_hypnograms$id),
                               make_bouts))
bouts <- merge(bouts, info, by = "id", sort = FALSE)
bouts <- bouts[order(bouts$id, bouts$episode), ]
bouts$disorder <- factor(ifelse(bouts$disorder == 1, "disorder", "none"),
                         levels = c("none", "disorder"))
bouts$sex <- factor(bouts$sex, levels = c("female", "male"))
rownames(bouts) <- NULL
newcastle_bouts <- bouts[, c("id", "episode", "gap", "status", "disorder",
                             "diagnosis", "sex", "age")]

# Checks: total sleep-window minutes are preserved
win <- vapply(split(newcastle_hypnograms, newcastle_hypnograms$id), function(z) {
  on <- which(z$stage != "W")
  (max(on) - min(on) + 1) * epoch_min
}, numeric(1))
wake_long <- vapply(split(newcastle_hypnograms, newcastle_hypnograms$id), function(z) {
  on <- which(z$stage != "W")
  r <- rle(z$stage[min(on):max(on)] != "W")
  sum(r$lengths[!r$values & r$lengths >= min_wake_epochs]) * epoch_min
}, numeric(1))
bout_sum <- tapply(newcastle_bouts$gap, newcastle_bouts$id, sum)
stopifnot(isTRUE(all.equal(as.numeric(bout_sum[names(win)]), as.numeric(win - wake_long))))

save(newcastle_hypnograms, file = "data/newcastle_hypnograms.rda", compress = "xz", version = 2)
save(newcastle_bouts, file = "data/newcastle_bouts.rda", compress = "xz", version = 2)
cat(sprintf("hypnograms: %d epochs, %d subjects\n", nrow(newcastle_hypnograms),
            length(unique(newcastle_hypnograms$id))))
cat(sprintf("bouts: %d rows, %d completed bouts, %d censored final bouts\n",
            nrow(newcastle_bouts), sum(newcastle_bouts$status == 1),
            sum(newcastle_bouts$status == 0 & newcastle_bouts$gap > 0)))
print(summary(as.vector(table(newcastle_bouts$id[newcastle_bouts$status == 1]))))
print(quantile(newcastle_bouts$gap[newcastle_bouts$status == 1]))
print(table(unique(newcastle_bouts[, c("id", "disorder")])$disorder))
