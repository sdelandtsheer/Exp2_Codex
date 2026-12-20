# Shared trophoblast chromatin marks extend beyond endogenous retroviruses

*Comparative genomics · Research manuscript · 19 December 2026*

## Abstract

Endogenous retroviruses (ERVs) can supply placental enhancers. When ERVs near the same gene carry enhancer-like chromatin in two species, that pattern could also reflect activity across the surrounding region. We asked whether chromatin marks recur more often at ERVs than at nearby nonrepeat sites in human and mouse trophoblast stem cells.

We examined 9,678 orthologous gene pairs with distal ERV fragments in both genomes. We classified ERVs with overlapping H3K27ac and H3K4me1 peaks outside H3K4me3 peaks as marked. Marked ERVs occurred near both orthologs in 254 pairs, compared with 216.7 expected after accounting for fragment number, local chromatin activity and gene expression (conditional odds ratio 1.62, 95% confidence interval 1.29–2.02).

Among 9,176 pairs with local controls, ERVs and controls both showed excess recurrence. The difference amounted to 1.72 additional pairs per 1,000 in favor of ERVs (95% bootstrap interval −0.11 to 3.56). Where an ERV and its control were both marked, they shared the same peak for each positive mark in almost 99% of cases in each species. Restricting the analysis to sites near acetylation maxima also left the difference uncertain.

Enhancer-like chromatin thus recurs near orthologous genes and extends to nearby nonrepeat DNA. How much of this regional pattern depends on ERV sequence remains unresolved.

## Introduction

An ERV can introduce a placental enhancer [1,2]. An existing enhancer can also activate an ERV [3,4]. Which process accounts for shared chromatin marks?

Frost and colleagues identified 12 genes near active ERVs in both human and mouse trophoblast stem cells [5]. At *ZFP42*, our screen detects MER39 in human and RLTR13D5 and RLTR17B_Mm in mouse (Fig. 1).

If trophoblasts repeatedly recruit ERVs near the same genes, we should see more shared hits than the number of available ERVs predicts. We tested this prediction, then asked whether the excess was larger at ERV positions than at nearby nonrepeat sites. Finally, we examined whether outgroup alignments could distinguish independent insertions from inherited sequence.

![Cohort counts and separate human and mouse peak tracks around ZFP42.](figures/Figure_1.png)

**Fig. 1 | From annotated fragments to comparable gene neighborhoods.** **a,** The expanded screen required at least one eligible fragment in each species. The matched analysis retained only fragments with a same-gene control. **b,** Bars show called peak intervals and ticks show eligible ERV midpoints assigned to *ZFP42* or *Zfp42*. Colored ticks meet all three chromatin criteria. Distances increase with genomic coordinate from each gene start (zero-based). The two axes do not imply sequence alignment. Adjacent MER39 fragments share a peak.

## Results

### The selected families show no clear excess

We first reconstructed the published comparison [5]. We recovered 12 shared hits and retained all 12 after excluding 53 rows from 25 multiply represented ortholog pairs. Among the remaining 15,288 pairs, 652 had a selected active ERV near the human gene and 351 near the mouse gene. At those frequencies, independence predicts 14.97 shared hits (one-sided *P* = 0.822 for enrichment, Fig. 2a). The count alone therefore gives little evidence of enrichment.

### A broader screen detects recurrence

The selected families cover only a fraction of the ERVs near each gene. We therefore applied a common chromatin criterion to ERV1, ERVK and ERVL in both species. We classified a fragment as marked when its midpoint overlapped H3K27ac and H3K4me1 peaks and lay outside H3K4me3 peaks. A single marked fragment within 50 kb of the assigned gene start made the neighborhood positive.

Among 9,678 eligible pairs, 664 human and 1,966 mouse neighborhoods were positive. Both species were positive in 254 pairs, 17.2% above the 216.67 expected after accounting for fragment number, local activity and expression (Fig. 2b). The conditional odds ratio was 1.62 (95% confidence interval 1.29–2.02, two-sided *P* = 2.62 × 10⁻⁵). Resampling linked neighborhoods gave 3.86 excess pairs per 1,000 (95% interval 1.97–5.80).

The excess persisted after removing *ZFP42*, restricting the analysis to nonoverlapping windows or omitting each of 20 common repeat labels in turn. Separate H3K27ac ChIP data gave a smaller association in the same direction (487 shared positives, 439.81 expected, Fig. 2c). This analysis reused the gene assignments and covariates.

Applying the expanded criteria to the original families left only 64 pairs (2 shared hits, 1.33 expected). Because eligibility and mark definitions also changed, we cannot attribute the difference between screens to family choice alone.

![Fixed-margin null distributions and a forest plot of conditional odds ratios.](figures/Figure_2.png)

**Fig. 2 | The expanded screen detects more shared neighborhoods than expected.** **a,b,** Bars give the probability of each count under independence with fixed totals, pooled in the selected-family comparison and stratified in the expanded screen. Each axis covers the central mass and the observed count. **c,** Points and whiskers show conditional odds ratios and 95% confidence intervals on a logarithmic scale. The vertical line marks independence. Each row uses its own eligible set and margins. Sensitivity analyses share observations.

### Recurrence extends to local controls

To isolate the association with ERV position, we paired each eligible midpoint with an unused nonrepeat site 2–5 kb away wherever possible. Across 9,176 ortholog pairs, ERVs yielded 239 shared positives against 201.47 expected. Controls yielded 226 against 204.24. In 154 pairs, both site classes were positive in both species. Only 20 pairs had one positive class and one negative class in each species (Fig. 3).

After subtracting the corresponding expected counts, the excess was 4.09 per 1,000 pairs at ERVs and 2.37 at controls. The paired difference was 1.72 (95% interval −0.11 to 3.56). Relaxing the adjustment increased both excesses, but all paired intervals included zero. A rotation test gave *P* = 0.0206, although it also disrupts the shared regional signal (Methods).

### Broad peaks limit spatial resolution

At human *ZFP42*, one 6,006-bp H3K27ac peak spans both marked MER39 fragments and their controls. Across the matched set, controls were marked beside 779 of 1,326 marked human ERV positions and 3,346 of 4,852 marked mouse positions. Of those jointly marked pairs, 769 (98.7%) and 3,309 (98.9%), respectively, shared a peak for each positive mark.

Among marked ERVs, controls were more often marked at 2 kb than at 5 kb in human (68% versus 25%) and mouse (75% versus 31%). Because matching favored closer sites, the distance groups differ in composition. Requiring proximity to a well-localized acetylation maximum left 21 shared ERV positives and 11 shared controls. The adjusted difference fell to 0.54 per 1,000 pairs (95% interval −0.45 to 1.54).

![Matched positions, co-marking by distance, the two-species state matrix and paired excess estimates.](figures/Figure_3.png)

**Fig. 3 | Nearby controls often sample the same peak as the ERV.** **a,** Arcs connect the two MER39 midpoints at human *ZFP42* to their respective controls. The narrow bar marks the reported H3K27ac maximum. **b,** Fractions give marked controls among marked ERV positions at each matching distance. **c,** Darker cells indicate more ortholog pairs. The outlined cells contain the 20 pairs with only one positive site class in each species. **d,** Points show observed minus expected recurrence per 1,000 matched pairs. Diamonds show ERV minus control excess, with 95% percentile intervals from 10,000 paired component resamples. All rows use the same 9,176 pairs.

### Few neighborhoods inform insertion history

A human–mouse comparison cannot by itself distinguish independent insertions from inherited sequence. We therefore searched for ERV fragments whose flanks align close together in rhesus macaque or rat while the midpoint lacks an alignment. Only 158 gene pairs met this criterion in both lineages. Seven human and twelve mouse neighborhoods were positive, with no overlap compared with 0.46 expected (Fig. 4). Even if the conditional odds ratio were 2, the probability of detecting enrichment was only 1.15%.

![Alignment categories for both species and exact probabilities for all four possible shared counts.](figures/Figure_4.png)

**Fig. 4 | The outgroup comparison has little power to detect recurrence.** **a,** Each bar partitions all eligible fragments within 50 kb in one genome, before ortholog filtering. A short gap is compatible with several histories. **b,** Given the margins of the 158 retained pairs, only three shared positives would meet the upper-tail criterion of 0.025. Bars show exact model probabilities under independence and an illustrative odds ratio of 2.

## Discussion

Enhancer-like chromatin recurs near the same genes in human and mouse trophoblast stem cells, and this recurrence extends to nearby nonrepeat DNA. ERV positions showed a larger excess than controls, but the interval for the difference includes both zero and a modest positive effect. The data therefore support regional recurrence while leaving the contribution of ERV sequence unresolved.

The *ZFP42* locus illustrates why. A regulatory environment shared across species could mark different repeats that happen to lie within it. Conversely, an ERV could help establish an active domain that also marks its control. Both mechanisms predict the observed overlap. A nearby control therefore helps account for regional activity while potentially absorbing part of a genuine ERV effect. The narrower peak criterion did little to distinguish these possibilities because it retained so few shared positives.

At individual loci, genetic perturbations have established a regulatory role for some ERVs [5,6]. Extending that inference across genes requires a reliable link between each element and its target. Nearest-gene assignment may miss the regulatory target, and differences in mappability, peak breadth or cell state can change which neighborhoods appear positive. These constraints limit what the genome-wide estimate can tell us about any one element.

Thousands of genes still represent a single comparison between species. Establishing independent recruitment would require evidence that the insertions arose separately and that each affects the orthologous gene. The most informative candidates would combine resolved insertion histories, chromatin signals separable from adjacent sites and independent evidence linking each element to its target. Recurrence at nearby nonrepeat sites provides a baseline against which to test such claims.

## Methods

### Data and design

We reanalyzed public processed data. We reconstructed the published comparison before running the expanded screen. The matched controls, additional ChIP data, outgroup analysis and localization checks followed the screen. The study was exploratory and unregistered. We used the original BioMart uniqueness filter, SeqMonk gene starts and selected intervals [5]. We required a start-to-interval distance below 50 kb and excluded stable-ID pairs with multiple joined rows.

### Chromatin and assignment

We used autosomal GENCODE protein-coding gene starts (hg38 v38 and mm10 M25). RepeatMasker LTR fragments from ERV1, ERVK and ERVL had to span at least 100 bp. We excluded midpoints within 2 kb of any gene or transcript start and assigned the rest to the uniquely nearest coding start less than 50 kb away. Fragments can share an insertion. We scored CUT&Tag peaks from the Frost study [5] (GSE200761). In separate H3K27ac ChIP data (GSE208361 and GSE42207), we required unique projection of mouse positions to mm9 and used acetylation alone.

### Conditional inference

Within each species we grouped genes by eligible fragment count (1, 2–4 or ≥5), any nonrepeat H3K27ac peak midpoint meeting the chromatin and distance criteria, and expression above −1 on the supplied scale. We crossed the species groups. In a stratum of *n* pairs with *h* human and *m* mouse positives, conditional independence and exchangeability predict *hm/n* joint positives. We summed expectations, convolved hypergeometric distributions, estimated a common odds ratio by conditional likelihood and inverted inclusive tails for 95% limits. Two-sided tests double the smaller tail, capped at one.

### Matched sites and spatial uncertainty

We tried both directions at 2, 3, 4 and 5 kb in order, alternating the first direction by midpoint parity. We excluded all RepeatMasker intervals, required the same gene and distance rules, and recomputed strata from successful matches. We subtracted the control excess from the ERV excess and scaled by 1,000 divided by the matched pair count.

We linked starts less than 100 kb apart in either genome. We sampled connected components with replacement and refitted margins in each draw, using 2,000 draws for the screen (4,911 components) and 10,000 paired draws for specificity (4,941 components). As a diagnostic, we rotated mouse residuals within chromosome and stratum 9,999 times. The two-sided test compares the centered contrast to its distribution after shifting. This procedure removes cross-species alignment even when both site classes share the same regional association.

### Peak localization and ancestry

We required marked sites to lie within 500 bp of an H3K27ac maximum spanning at most 250 bp (SEACR [7], field 6). We retained the original matched strata. For outgroup checks, we required unique, collinear flanking anchors 50 and 150 bp from each fragment end on one chain (rheMac10 or rn6), 85–115 bp between same-side anchors, 60–140 intervening bases between inner anchors and an unmapped midpoint. Deletion or alignment failure can mimic this pattern.

## Data and code availability

The archive includes accessions, checksums, tables, analysis and plotting code, and a technical supplement. The [original comparison](https://github.com/MBrancoLab/Frost_2022_hTroph) is public. The manuscript and analysis used AI assistance. Authorship, funding and competing interests remain unconfirmed.

## References

1. Chuong, E. B. et al. Endogenous retroviruses function as species-specific enhancer elements in the placenta. *Nat. Genet.* **45**, 325–329 (2013). [doi:10.1038/ng.2553](https://doi.org/10.1038/ng.2553)
2. Sun, M.-A. et al. Endogenous retroviruses drive lineage-specific regulatory evolution across primate and rodent placentae. *Mol. Biol. Evol.* **38**, 4992–5004 (2021). [doi:10.1093/molbev/msab223](https://doi.org/10.1093/molbev/msab223)
3. Glaser, J. et al. Enhancer adoption by an LTR retrotransposon generates viral-like particles, causing developmental limb phenotypes. *Nat. Genet.* **57**, 1766–1776 (2025). [doi:10.1038/s41588-025-02248-5](https://doi.org/10.1038/s41588-025-02248-5)
4. Wong, E. W. P. et al. Disruption of TAD hierarchy promotes LTR co-option in cancer. *Nat. Genet.* **57**, 1754–1765 (2025). [doi:10.1038/s41588-025-02239-6](https://doi.org/10.1038/s41588-025-02239-6)
5. Frost, J. M. et al. Regulation of human trophoblast gene expression by endogenous retroviruses. *Nat. Struct. Mol. Biol.* **30**, 527–538 (2023). [doi:10.1038/s41594-023-00960-6](https://doi.org/10.1038/s41594-023-00960-6)
6. Todd, C. D. et al. Functional evaluation of transposable elements as enhancers in mouse embryonic and trophoblast stem cells. *eLife* **8**, e44344 (2019). [doi:10.7554/eLife.44344](https://doi.org/10.7554/eLife.44344)
7. Meers, M. P., Tenenbaum, D. & Henikoff, S. Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. *Epigenetics Chromatin* **12**, 42 (2019). [doi:10.1186/s13072-019-0287-4](https://doi.org/10.1186/s13072-019-0287-4)
