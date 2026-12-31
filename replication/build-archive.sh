#!/usr/bin/env bash
# Build the JSS replication archive, recurSurvTests-replication.zip.
#
# Run from the repository root (a git checkout):
#   bash replication/build-archive.sh [output-dir]
#
# The archive holds the package source, the manuscript source, every
# simulation script and stored summary under data-raw/ (without the raw
# per-replicate .rds files, which are on GitHub), and replication/. It
# regenerates replication/replication.R from the manuscript and renders
# replication/replication.html with the installed recurSurvTests.
set -euo pipefail

if [[ ! -d .git || ! -f data-raw/trace-manuscript-numbers.R ]]; then
  echo "Run this script from the root of a recurSurvTests git checkout." >&2
  exit 1
fi
out_dir="${1:-.}"
mkdir -p "$out_dir"
out_dir="$(cd "$out_dir" && pwd)"
name=recurSurvTests-replication

Rscript replication/make-replication-script.R
Rscript -e 'rmarkdown::render("replication/replication.R", knit_root_dir = getwd(), quiet = TRUE)'

stage="$(mktemp -d)/$name"
mkdir -p "$stage"
{
  git ls-files DESCRIPTION NAMESPACE LICENSE NEWS.md README.md R man data inst tests
  git ls-files data-raw | grep -vE '\.rds$|^data-raw/slurm-logs/'
  echo docs/zhao-validation/comparison.csv
  echo docs/zhao-validation/input-manifest.csv
  echo docs/zhao-validation/report.md
  git ls-files vignettes/jss-manuscript.qmd vignettes/jss-supplement.qmd \
    vignettes/references.bib vignettes/manuscript-helpers.R vignettes/_extensions
  git ls-files --cached --others --exclude-standard replication
  echo replication/replication.html
  ls replication/output/*.pdf
} | sort -u | while read -r f; do
  mkdir -p "$stage/$(dirname "$f")"
  cp "$f" "$stage/$f"
done

rm -f "$out_dir/$name.zip"
(cd "$(dirname "$stage")" && zip -qr "$out_dir/$name.zip" "$name")
rm -rf "$(dirname "$stage")"
echo "Wrote $out_dir/$name.zip ($(du -h "$out_dir/$name.zip" | cut -f1))"
