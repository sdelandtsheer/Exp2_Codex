# Shared trophoblast chromatin extends beyond endogenous retroviral sites

[Read the complete PDF](Trophoblast_Chromatin.pdf) · [Article text](Manuscript.md) · [Technical supplement](Supplement.md)

The PDF contains ten article pages, including six figures, two tables and 36 linked references, followed by nine supplementary pages. Each footer links to the article, references and supplement. The first page of the supplement links to the other eight. Authorship, institutional requirements and the remaining declarations await author confirmation.

## Figures and evidence

| Figure | What it shows | Sources within the repository archives |
| --- | --- | --- |
| [1](figures/Figure_1.pdf) | Gene selection and chromatin at ZFP42 | Article_source.zip, data/Fig1_3_* and data/Fig1_4_flow.tsv |
| [2](figures/Figure_2.pdf) | Conditional recurrence and sensitivity | Article_source.zip, data/Fig1_null.tsv and data/Fig2_models.tsv. Additional_file_2.zip, figures/regional.csv |
| [3](figures/Figure_3.pdf) | Which species distinguish ERVs from controls | Additional_file_2.zip, revision/partition/ |
| [4](figures/Figure_4.pdf) | Peak sharing, distance and localization | Article_source.zip, data/Fig3_* and data/Fig2_3_effects.tsv. Additional_file_2.zip, core/h_matches.csv and core/m_matches.csv |
| [5](figures/Figure_5.pdf) | Alternative profiles and matched fragments | Additional_file_2.zip, revision/cross/contrasts.csv and revision/cross/paired_bands.csv |
| [6](figures/Figure_6.pdf) | Sister-genome screen, power and reciprocal flanks | Article_source.zip, data/Fig1_4_flow.tsv, data/Fig4_power.tsv and study/analysis/flank_model.json. Additional_file_2.zip, history/comparisons.csv |

The first table uses revision/match/estimates.csv and the original matched contrast. The second uses revision/cross/regional_OR.csv. Both reside in the [numerical archive](../manuscript/Additional_file_2.zip). The original tables S1–S9 and the threshold comparison have been retypeset with updated citation numbers. Additional summaries on pages S2 and S8 report panel changes and simultaneous intervals. References appear in order of first citation. The six-species preprint is cited for its reported scope only.

## Reproduction

Use a complete checkout. The renderer reads the [earlier article package](../concise/Article_source.zip) for the licensed fonts, plotted locus data, distance counts and exact distributions. The full numerical archive supplies the revision results. Both inputs are already versioned. Install the pinned requirements in a Python 3.12 environment. The following commands run from the repository root.

```console
python -m pip install -r article/requirements.txt
python verify_release.py
python article/verify.py
python article/build.py
python article/verify.py
```

The first verification checks the original study and data. The article verifier checks the release hashes, reconstructs the paired contrast under all three scoring rules, recounts the distance bins, compares all original supplementary table rows, and checks PDF pagination, figure text and links. The build writes the combined PDF and six vector masters. The manuscript and appendix Markdown files contain the text and explicit page and column breaks. An intentional change to the publication files requires refreshing article/SHA256SUMS.txt after review.

For a new analysis from the provider files, follow the [study instructions](../study/README.md). Rendering uses archived results and requires no network access. The discovery and follow-up comparisons are exploratory. Attribution of chromatin marks to a particular sequence or a separate evolutionary gain would require additional evidence.
