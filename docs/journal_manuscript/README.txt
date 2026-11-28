CURRENT JOURNAL MANUSCRIPT

Entry point: main.tex
Manuscript body: main.tex includes one file per main section from sections/
Section files: sections/01_introduction.tex through sections/14_assumptions_and_information.tex
Temporary overview: manuscript_overview.tex
Bibliography: references.bib
Figures: PDF files in this folder and images under figures/
Local PDF from the last command-line build: main.pdf

Build from this folder:
  bash build.sh

The build updates main.pdf here and writes the export at this path relative to the
Seafloor Planner project root:
  output/pdf/terrain_aware_survey_journal_draft.pdf
The command-line build writes auxiliary files under the project root:
  tmp/pdfs/journal_manuscript

Temporary overview: comment out \input{manuscript_overview} in main.tex to omit it.

Backup and supporting material
-----------------------------
The original folder contents are preserved in:
  backup/2026-10-29/
This includes older compiler/PDF outputs, the standalone task summary and
checklist, figure generators, PNG previews, research/provenance notes and the
previous README. Retained manuscript inputs also have snapshot copies there.
MANIFEST.json records original file hashes and which files were moved/copied.

Organization performed 29 October 2026. Manuscript text, authors, references
and the six required figure PDFs are unchanged.
