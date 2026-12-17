# Sensitivity to replacing trophoblast chromatin profiles

**The mouse substitution reduced regional recurrence.** The estimated difference between ERV and nearby nonrepeat positions remained positive in each comparison. Intervals for every paired change in that difference included zero. The B6 comparison changed mouse line and peak processing together. The human substitution reused CT27. These tests do not establish independent two-species replication or ERV specificity.

## Results

All estimates are residual joint positives per 1,000 ortholog pairs. Values in brackets are exploratory percentile 95% intervals from 10,000 shared component draws. Changes subtract the original result in the same frame and draw.

| Replacement | Regional joint / expected | Regional R | Paired change in R | Direct D | Paired change in D |
|---|---:|---:|---:|---:|---:|
| Neither | 254 / 216.67 | 3.86 [1.96, 5.69] | — | 1.72 [−0.11, 3.62] | — |
| Mouse B6 | 35 / 26.68 | 0.86 [−0.05, 1.83] | −3.00 [−4.86, −1.06] | 0.92 [−0.42, 2.19] | −0.80 [−2.92, 1.24] |
| Human CT27 ChIP | 320 / 257.18 | 6.49 [4.11, 8.63] | 2.63 [0.26, 4.77] | 3.04 [0.30, 5.71] | 1.33 [−1.49, 4.05] |
| Both | 49 / 31.46 | 1.81 [0.70, 2.95] | −2.05 [−4.11, 0.04] | 1.06 [−0.60, 2.58] | −0.66 [−3.08, 1.56] |

The human-only direct interval excludes zero. Its paired change from discovery includes zero, and this substitution shares the CT27 line. These are exploratory intervals across multiple correlated outcomes. A direct difference can arise under common regional activation with unequal marginal rates. No null calibration for a new assay mix or biological line-level population is implied.

## Methods and checks

The [plan](PLAN.md) and [input hashes](freeze.json) were frozen on 17 December 2026 at 07:55:09 UTC before rescoring. The analysis reused the original 9,678 regional pairs and 9,176 matched pairs, their separate opportunity bins, original local nonrepeat activity and expression indicators, and fixed 2–5 kb controls. No genomic positions or pairs were dropped by substitution. For each species, any fragment midpoint or corresponding control with H3K27ac and H3K4me1 but no H3K4me3 counted as a positive in that arm. Original labels were reconstructed from peaks and agreed at every included site and gene. Within strata, expected joint counts were the product of human and mouse positive totals divided by the stratum size. R is 1,000 times summed observed minus expected, divided by frame size. D is R at matched ERV positions minus R at their matched controls.

All arms share 10,000 bootstrap draws, seed 20261216. We formed 4,911 transitive components on the regional frame by joining pairs with same-chromosome TSS separation below 100 kb in either species. The largest contained 21 pairs. Each draw sampled 4,911 components with replacement and restricted those weights to the matched frame, recomputing every conditional margin. This preserved links through genes lost to matching. The 4,856 represented components on the matched frame differ from the 4,941 formed by reclustering that frame alone. Original matched intervals can therefore differ slightly from matched-only resampling. An independent algorithm reproduced the replacement labels using 567,732 site queries and repeated the first 12 bootstrap draws as literal rows, with maximum absolute error below 1e−13. All draw-level direct differences were checked.

[Amante et al.](https://doi.org/10.26508/lsa.202603923) identified separately derived C57BL/6 TSCs and acknowledged reuse of [GSE200761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200761) for GFP TSCs. We used the [GSE316712](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316712) B6 mTSC sample BEDs GSM9458912–14, mm10, GoPeaks. No tissue or differentiated sample was pooled. Gene positives fell from 1,966 to 225, with 194 retained, 1,772 lost and 31 gained. Marked regional midpoints fell from 5,296 to 273 among 83,266. The median autosomal H3K27ac width fell from 6,356.5 bp to 800 bp and H3K4me1 width from 7,882 bp to 650 bp. This large change in detection makes attribution to biological line differences alone untenable.

[Kim et al.](https://doi.org/10.1038/s41467-024-45669-2) deposited [GSE212265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212265) CT27 TSC ChIP peak tables on hg38. The original analysis and [GSE208361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208361) also use CT27. No autosomal H3K27ac intervals matched exactly between the two ChIP peak sets (45,178 and 32,163 intervals), which does not establish different source material. Of 664 original positive genes, 360 remained positive and 548 new genes were called, yielding 908 positives. The alternative human text coordinates were treated as BED-like. Moving the starts of all three tracks back one base produced human-only R 6.41 and D 3.00, and dual replacement R 1.91 and D 1.06. Both replacement panels furnish one processed peak file per mark, precluding replicate consensus. Single-sample IgG or input records are documented, without verified one-to-one pairing to individual libraries.

## Reproduction files

Use the project interpreter from this directory. The supplied freeze is immutable. Run python -B distribution.py to regenerate the analysis and verification. The public distribution omits supporting web pages and sample contact metadata. Their original hashes are recorded in freeze.json. All computational inputs are checked. For a fresh fetch use collect.py and freeze.py in a new copy preserving the relative paths. A serialization issue was corrected in the original run without changing any endpoint.

- [Processed data, dates and checksums](processed_sources.json), [peak QC](peak_qc.tsv), [frame losses](site_attrition.tsv) and [site and gene transitions](call_transitions.tsv)
- [Regional labels](regional_calls.tsv), [matched labels](matched_calls.tsv), [conditional totals](margins.tsv) and [all estimates and paired changes](estimates.tsv)
- [Draws](bootstrap.npz), [versions and component counts](run.json), [independent verification](verification.json), [analysis](assay.py) and [checks](verify.py)

