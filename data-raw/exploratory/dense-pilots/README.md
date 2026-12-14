# Dense-event pilot scripts (exploratory, not validation)

Small scripts written on 2026-12-14 while planning `docs/roadmap.md`. They are
quick checks with few replicates and no saved output. Run from the package root.

- `bias.R`: Wang-Chang and naive pooled-KM bias when gaps follow a persistent
  two-state Markov (burst/recovery) process inside a 480-minute window. The
  pilot found the maximum WC bias was about 0.012--0.013 at stay probability
  0.97--0.995, against -0.03 to -0.08 for pooled KM.
- `tod.R`: identical gap process in both arms, with bout scale drifting over
  the night; arms differ only in recording length. The pilot found
  `wc_logrank()` rejected in 48% of 200 replicates at alpha = 0.05.
- `time.R`: run time of `wc_logrank()` with 100 subjects x 200 gaps. It took
  0.12 s on a 30-second epoch grid (53 unique times) and 16.4 s with
  continuous times (20,000 unique times).

Treat every number above as a lead to confirm with a properly designed,
seeded simulation. Do not treat any of them as a result.
