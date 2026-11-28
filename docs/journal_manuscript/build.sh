#!/usr/bin/env bash
set -euo pipefail

source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd -- "$source_dir/../.." && pwd)"
build_dir="$repo_dir/tmp/pdfs/journal_manuscript"
output_dir="$repo_dir/output/pdf"
mkdir -p "$build_dir" "$output_dir"
cd "$source_dir"

pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build_dir" main.tex
(
  cd "$build_dir"
  BIBINPUTS="$source_dir:" bibtex main
)
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build_dir" main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build_dir" main.tex
cp "$build_dir/main.pdf" "$source_dir/main.pdf"
cp "$build_dir/main.pdf" "$output_dir/terrain_aware_survey_journal_draft.pdf"
printf '\nBuilt %s\n' "$output_dir/terrain_aware_survey_journal_draft.pdf"
