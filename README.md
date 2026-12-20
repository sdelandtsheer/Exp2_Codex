# Shared trophoblast chromatin extends beyond endogenous retroviral sites

**[Read the complete manuscript and supplement](article/Trophoblast_Chromatin.pdf)** · [Article text](article/Manuscript.md) · [Figures and reproduction](article/README.md) · [Source tables](manuscript/Additional_file_2.zip)

The integrated edition of 20 December 2026 has a ten-page article followed by nine supplementary pages in the same PDF. The main contribution is illustrated in [Figure 3](article/figures/Figure_3.pdf). Authorship and institutional declarations await confirmation. The manuscript has not been submitted through this repository.

## Question and result

Do orthologous human and mouse genes carry marked endogenous retroviral (ERV) fragments more often than expected? If so, how much of that association distinguishes ERV positions from nearby nonrepeat positions in both species?

Of 9678 eligible ortholog pairs, 254 carried marked ERVs in both species against 216.67 expected under the stratified independence model. The conditional odds ratio was 1.62 (95% interval 1.29–2.02).

Among 9176 pairs with nearby controls, ERVs had 1.72 more joint positives per 1000 pairs above expectation than controls (95% paired bootstrap interval −0.11 to 3.56). In the broad-peak analysis, 1.52 of the estimated 1.72 per 1,000 arose where only one species distinguished the sites and the other marked both. The remaining 0.20 arose from concordant exclusive calls. Both components have wide intervals. Only 20 pairs distinguished the two site types in both species. These data support recurrence of marked neighborhoods. ERV preference and independent evolutionary recruitment remain unresolved.

## Previous editions

[Original 29-page manuscript](manuscript/Full_manuscript.pdf) · [Original main article](manuscript/Mobile_DNA.pdf) · [Original supplement](manuscript/Additional_file_1.pdf)

### Five-page edition

[Read the concise paper](concise/Trophoblast_Chromatin.pdf) · [Markdown](concise/Manuscript.md) · [Figures](concise/figures/) · [Article sources and technical supplement](concise/Article_source.zip)

The 19 December 2026 edition presents the original paired analysis and a breakdown of control activity by distance. The longer *Mobile DNA* manuscript above includes additional rematching, calibration and alternative chromatin profiles. The two editions use the same underlying study.

## Repository guide

| Path | Contents |
| --- | --- |
| [Integrated manuscript](article/Trophoblast_Chromatin.pdf) | Current edition with six figures, references and the technical supplement |
| [Original full manuscript](manuscript/Full_manuscript.pdf) | 29 pages including four captioned figures and a technical supplement |
| [Original editable article](manuscript/Mobile_DNA.docx) | Main text, editable tables, figure legends and references |
| [Original figures](manuscript/) | Separate publication-sized vector PDFs |
| [Additional file 2](manuscript/Additional_file_2.zip) | 92 numerical source tables with a guide and checksums |
| [Additional file 3](manuscript/Additional_file_3.zip) | Portable snapshot of the tracked study sources |
| [Study](study/) | Original analysis, data acquisition, validation and reproduction instructions |
| [Revision](study/revision/) | Manuscript text, figures, decomposition, rematching, calibration and alternate chromatin profiles |

## Verification

For the integrated PDF, follow the [article instructions](article/README.md) and run `python article/verify.py`. This checks the publication files, recalculates the partition and distance data, and verifies that the original supplementary tables are preserved.

Run the following command at the repository root with Python 3.13. It uses only the standard library and does not download data.

```console
python verify_release.py
```

The check compares all manuscript files to [their SHA-256 digests](SHA256SUMS.txt), verifies every indexed data table, checks that the code archive matches the source files, and recomputes headline statistics from the tables. It also checks the recorded replay comparisons for 26 original outputs and 35 revision tables.

For the full computational analysis, follow the [Windows reproduction guide](study/README.md) in a fresh clone. The programs require additional public downloads and write intermediate files. The original and revised analyses were verified in stages using cached, checked inputs. A complete new online run depends on the external providers continuing to serve the recorded versions.

## Data and provenance

The analysis uses public processed annotations and cell-line datasets. Source accessions, assembly versions, dates and checksums are recorded in the manuscript and the source tables. Provider terms continue to apply. Large source downloads, personal contact metadata, internal correspondence and author-only materials are excluded. The public copy preserves the revision plan digest and timestamp using a relative path.
