# Shared trophoblast chromatin extends beyond endogenous retroviral sites

## Abstract

Endogenous retroviruses (ERVs) can supply placental enhancers. Finding marked ERVs near the same gene in two species suggests repeated recruitment, but the surrounding chromatin could account for the overlap.

We compared enhancer-like chromatin in human and mouse trophoblast stem cells. Among 9,678 ortholog pairs with nearby ERVs in both genomes, 254 carried marked ERVs in both species, against 216.67 expected after accounting for fragment number, local activity and expression (conditional odds ratio 1.62, 95% confidence interval 1.29–2.02).

For 9,176 pairs, we compared ERVs with nearby nonrepeat sites. The excess over expectation was 1.72 pairs per 1,000 greater at ERVs (95% bootstrap interval −0.11 to 3.56). Of this difference, 1.52 arose where only one species distinguished the sites and the other marked both. Only 20 pairs distinguished site classes in both species. Rematching for GC content, mappability and distance gave 0.69 (−1.34 to 2.74). Changing the mouse cell line and peak processing reduced regional excess from 3.86 to 0.86 per 1,000.

**Enhancer-like chromatin recurs near orthologous genes. Most of the estimated ERV advantage in the broad peaks came from pairs that provide evidence of a local preference in only one species. Preferential recruitment of ERVs in both lineages remains unresolved.**

## Introduction

At *ZFP42*, active chromatin covers MER39 fragments in human trophoblast stem cells and different ERVs in mouse (Fig. 1). Frost and colleagues identified 12 such gene neighborhoods, ten with expression in both species [1]. ERVs contribute to lineage-specific placental regulation [2,3,4]. Their repeated proximity to the same genes raises a question about how those genes evolve.

<!-- col -->

The more ERVs a gene has nearby, the more chances it has to carry a marked fragment. A broadly active region can also mark adjacent nonrepeat DNA. We therefore asked first how often the same genes had marked ERVs, then how often each species distinguished ERVs from local controls. Separating these comparisons lets us measure what the overlap can establish about positional preference.

[Figure 1](figures/Figure_1.pdf)

**Fig. 1 | From gene pairs to individual sites.** **a,** Successive eligibility filters. Counts in the final row refer to matched ERV midpoints. **b,** Peak intervals at *ZFP42* and *Zfp42* in the discovery data. Orange diamonds identify fragments carrying H3K27ac and H3K4me1 outside H3K4me3 peaks. Two human MER39 fragments share a peak. Offsets increase with genome coordinate from each zero-based gene start. The axes do not imply sequence alignment.

<!-- next -->

## Results

### Revisiting the 12 reported neighborhoods

We recovered every published pair and all 24 gene-to-ERV distances [1,5]. Of 15,341 joined records representing 15,313 pairs, 53 records mapped to 25 pairs more than once. Removing them left 15,288 unique pairs. No joined record lay within two bases of the 50 kb cutoff.

Under the original rule, 652 human and 351 mouse genes qualified. Their overlap of 12 was compatible with the 14.97 expected from those margins alone (odds ratio 0.79, 95% confidence interval 0.40–1.41). This benchmark describes a selected set of ERV families. Nearby genes can share intervals, as *THRSP* and *KCTD14* did in both species (Table S1).

### A broader screen detects recurrence

Among 14,740 autosomal protein-coding pairs, 9,678 had a distal ERV within 50 kb of each ortholog. We scored 62,700 human and 83,266 mouse fragments. Of the eligible genes, 664 human and 1,966 mouse genes had at least one marked ERV.

<!-- col -->

### The excess persists across genomic windows

Accounting for fragment supply, nonrepeat activity and expression gave 216.67 expected joint positives. We observed 254, an excess of 3.86 per 1,000 pairs (95% bootstrap interval 1.97–5.80). The conditional odds ratio was 1.62 (1.29–2.02, two-sided model *P* = 0.0000262). In 65 of 125 strata the overlap could vary. Power at twice the odds exceeded 99.9%.

The association persisted at 25 and 100 kb and in disjoint windows (Fig. 2). Dropping each of the ten most frequent active repeat labels per species gave excesses of 3.66–4.01 per 1,000. No chromosome deletion reversed the sign. Changing transcript choice, merging fragments or requiring half-interval coverage gave similar results (Table S2).

Applying the expanded rules to the original families left only 64 pairs, two joint positives and an unbounded odds ratio. Family choice, gene assignment and the chromatin criterion changed together, precluding attribution to one change.

[Figure 2](figures/Figure_2.pdf)

**Fig. 2 | Shared marked ERVs exceed expectation in the expanded screen.** **a,b,** Exact fixed-margin distributions under simple independence for the selected families and conditional independence for the expanded screen. Dashed lines mark expectations. Axes differ between panels. **c,** Odds ratios and equal-tail 95% confidence intervals. The last two rows use H3K27ac alone. Table S2 also reports both assays in disjoint windows.

<!-- next -->

## Which gene pairs distinguish ERVs from controls?

We matched distal ERVs to nonrepeat sites 2–5 kb away, requiring the same assigned gene. This left 9,176 ortholog pairs. Marked ERVs occurred near both orthologs in 239 pairs, against 201.47 expected. Controls also recurred, in 226 pairs against 204.24 expected. The excesses were 4.09 and 2.37 per 1,000. Their difference, *D*, was 1.72 (95% paired interval −0.11 to 3.56).

A gene can carry marks at ERVs alone, controls alone, both or neither. Consider a human gene marked only at an ERV. If its mouse ortholog is marked at both the ERV and the control, the pair adds one shared ERV hit and no shared control hit. The mouse data alone give no evidence of local preference.

<!-- col -->

We separated cases like this from pairs in which each species marked just one class (Fig. 3). The former contributed 1.52 per 1,000 (−0.36 to 3.38). The latter contributed 0.20 (−0.51 to 0.92). We estimated both contributions over all 9,176 pairs. Their uncertainty precludes assigning a precise fraction of the population difference to either term.

In 154 pairs both genes marked both classes, so their contributions canceled. Only 20 pairs distinguished classes in both species. Eight favored ERVs twice, six favored controls twice and six favored opposite classes. Including these opposite preferences gave a signed covariance of 0.94 per 1,000 (−0.07 to 1.81), which includes agreement on controls.

[Figure 3](figures/Figure_3.pdf)

**Fig. 3 | Most of the estimated difference comes from pairs that distinguish sites in one species.** **a,** Examples of gene-level calls. A filled symbol denotes at least one marked site of that class. **b,** Observed and expected counts for all 16 combinations. The outline identifies the 20 pairs with one positive class per species. Color indicates the sign applied to each observed-minus-expected count. **c,** Contributions per 1,000 pairs and paired 95% intervals from 10,000 component resamples. The two single-species contributions sum to the one-species estimate before rounding. All scoring rules retain the same 9,176 pairs (Table S7).

<!-- next -->

## Broad peaks limit positional resolution

### What the nearby controls share

Median H3K27ac peaks spanned 6.41 kb in human and 6.36 kb in mouse, exceeding the maximum 5 kb separation of matched sites. Of 52,023 human and 75,487 mouse matches, both sites were marked in 779 and 3,346, respectively. Within this subset, 98.7% and 98.9% shared the same peak for each activating mark (Fig. 4).

As distance increased from 2 to 5 kb, the fraction of marked ERVs with marked controls fell from 68% to 25% in human and from 75% to 31% in mouse. We tried nearer sites first, so distance also reflects control availability.

Recoding matches that shared both peaks as unmarked left 60 joint ERV hits and 61 joint control hits. The difference was −0.19 per 1,000 (−1.93 to 1.60). This diagnostic uses the outcome to recode sites.

<!-- col -->

### Localizing the signal changes its composition

Requiring proximity to acetylation maxima left 21 joint ERV hits and 11 control hits. The estimated difference was 0.54 per 1,000 (−0.45 to 1.54). Pairs distinguishing sites in both species contributed 0.55. The one-species term fell to nearly zero as most positive calls disappeared.

### Dependence on local activity

Omitting nonrepeat activity from the adjustment gave a difference of 0.96 per 1,000. Adjusting only for fragment counts gave 0.72. Both site classes showed larger excesses with less adjustment (Fig. 4d).

Leaving out individual chromosomes kept all estimates positive. Approximate chromosome jackknife intervals included zero in both genomes (human −0.54 to 3.97, mouse −0.46 to 3.89).

[Figure 4](figures/Figure_4.pdf)

**Fig. 4 | Nearby controls often share the peaks that mark an ERV.** **a,** Two matched human MER39 fragments at *ZFP42*. The bars show called intervals and the vertical tick identifies the H3K27ac maximum. **b,** Co-marking by distance, conditional on a marked ERV. Fractions give co-marked sites over marked ERVs. **c,** Peak identity among jointly marked site pairs. **d,** Each site class has its own expected overlap. Points at right show their difference with paired 95% bootstrap intervals. The localized analysis uses the full adjustment.

<!-- next -->

## Control choice and chromatin measurements

### Separating balance from fragment selection

After masking, GC content differed between ERVs and controls (standardized differences 0.47 in human and 0.25 in mouse). Rematching for GC, mappability and distance to the transcription start site (TSS) reduced all absolute site imbalances to at most 0.016. The difference fell to 0.69 per 1,000 (Table 1).

However, among the 8,786 pairs with the same ERV fragments under both procedures, the estimates were 1.54 and 1.50. The paired change was −0.04 (−1.76 to 1.56). Changing which fragments qualified contributed to the apparent shift. Restricting near matches to one side of the TSS changed little.

Only 3,788 pairs supported comparisons at both distances. The far-minus-near change was −0.29 (−2.87 to 2.61). Every farther control crossed the TSS, as required by the 5 kb distance tolerance at offsets of 10 kb or more.

<!-- col -->

### A second mouse profile changes absolute excess

Replacing the mouse data with a separately derived B6 line and different peak processing reduced median H3K27ac width from 6,356.5 to 800 bp [6,7]. Positive genes fell from 1,966 to 225, with 194 in common. Regional excess fell from 3.86 to 0.86 per 1,000 (change −3.00, −4.86 to −1.06). The odds ratio stayed similar (Table 2).

With alternative human CT27 profiles [8,9], *D* was 3.04 (0.30 to 5.71) on original controls, but the simultaneous interval was −0.34 to 6.43. Rematching gave −0.77 (−3.49 to 1.79). At identical fragments the change was −2.40 (−4.74 to −0.17), with a simultaneous interval of −5.30 to 0.51. Replacing both profiles gave 1.06 (−0.60 to 2.58) on original controls. All intervals for paired changes in *D* relative to discovery included zero (Fig. 5 and Table S8). The human comparison was particularly sensitive to control placement.

<!-- table1 -->

**Table 1 | Matching and control distance.** Excesses per 1,000 pairs. Intervals use 10,000 draws within each cohort. The caliper row retains qualifying original placements. Common rows fix the fragments. Values round independently.

| Control comparison | Pairs | ERV excess | Control excess | D | 95% interval |
| --- | --- | --- | --- | --- | --- |
| Original near | 9,176 | 4.09 | 2.37 | 1.72 | −0.11 to 3.56 |
| Rematched near | 9,010 | 3.25 | 2.55 | 0.69 | −1.34 to 2.74 |
| Same side only | 8,963 | 3.14 | 2.60 | 0.54 | −1.49 to 2.62 |
| Original passing calipers | 6,062 | 0.19 | 0.78 | −0.59 | −2.50 to 1.33 |
| Common, near | 3,788 | 2.42 | 1.05 | 1.38 | −0.85 to 3.53 |
| Common, far | 3,788 | 2.42 | 1.33 | 1.09 | −1.71 to 4.06 |

<!-- table2 -->

**Table 2 | Alternative three-mark profiles.** Human and mouse columns count genes with a marked ERV. All rows use 9,678 pairs. The odds ratio (OR) has equal-tail 95% confidence limits.

| Panel | Human | Mouse | Joint | Expected | Excess per 1,000 | OR (95% limits) |
| --- | --- | --- | --- | --- | --- | --- |
| Discovery | 664 | 1,966 | 254 | 216.67 | 3.86 | 1.62 (1.29–2.02) |
| B6 mouse | 664 | 225 | 35 | 26.68 | 0.86 | 1.58 (0.98–2.48) |
| CT27 ChIP | 908 | 1,966 | 320 | 257.18 | 6.49 | 1.79 (1.48–2.16) |
| Both | 908 | 225 | 49 | 31.46 | 1.81 | 1.96 (1.34–2.84) |

[Figure 5](figures/Figure_5.pdf)

**Fig. 5 | The effect of rematching depends on the chromatin profiles.** **a,** Differences for the original and rematched cohorts. **b,** Paired changes at identical fragments. Pointwise 95% intervals use 10,000 draws from regional components, retaining links through genes outside each matched cohort. This accounts for the small interval differences from Table 1.

<!-- next -->

## What the overlap can establish

### Equal responses can yield unequal excesses

Among matched pairs the ratio of conditional odds ratios for ERVs versus controls was 1.19 (95% interval 0.92–1.54) for broad marks and 1.33 (0.53–3.32) near acetylation maxima. We simulated a regional signal that affected each marked class equally while retaining unequal marking rates.

Under that model, the population difference was +0.58 per 1,000 and the ratio of odds ratios was 0.97. In 1,000 simulations the paired interval missed the true difference in 4.4% of datasets and excluded zero in 9.8% (Tables S4 and S9). Zero was not the generating value. Thus an interval can have nominal coverage even when its reference value fails to represent a particular biological mechanism.

Scoring acetylation alone gave 347 joint calls by CUT&Tag and 487 by ChIP-seq among 9,669 callable pairs [2,10,11,12]. Only 180 joint calls overlapped. The regional association persisted despite substantial changes in which genes qualified.

<!-- col -->

### Few pairs resolve insertion history

Recurrence could reflect separate insertions, inheritance or loss. We first sought short gaps in the sister genomes at putative insertion sites. Of 9,678 eligible pairs, 7,019 had classified fragments on both sides, but only 158 had short-gap candidates in both lineages (Fig. 6).

None of the 158 pairs was jointly marked, against 0.46 expected. The upper 95% odds ratio limit was 14.56. With only 1.15% power at twice the odds, the absence of overlap carries little information about convergence.

Reciprocal flank mapping [13] gave only 18 pairs with interpretable evidence from a sister and a deeper relative in each lineage. None had all four comparison states on both sides (Table S6). No pair therefore met the strictest criterion for separate gains.

Human promoter contacts [14,15] were too sparse to test target enrichment. Multiple fragments reused links, and the two resolutions came from a single merged call set. Proximity alone cannot establish the regulated gene.

[Figure 6](figures/Figure_6.pdf)

**Fig. 6 | Alignment and statistical power constrain evolutionary inference.** **a,** The initial sister-species screen covers all assigned distal fragments before requiring a bilateral opportunity. **b,** Exact probabilities for zero to three joint calls in 158 pairs under independence and an odds ratio of two. Numbers are percentages. Three joint calls are required for upper-tail rejection. **c,** Reciprocal returns of both flanks among fragments in the primary cohort, before assembly-gap and annotation checks. A successful return alone cannot establish insertion history.

<!-- next -->

## Discussion

**In trophoblast stem cells, marked ERVs recurred near orthologous genes. Most of their estimated advantage over nearby nonrepeat DNA arose when only one species distinguished ERVs from controls. A shared hit can therefore identify a recurrently active neighborhood even when the evidence for ERV preference comes from just one lineage.**

### What a shared hit can mean

The distinction matters because a chromatin peak can span several regulatory elements. An ERV might activate a domain that includes its control. Alternatively, an enhancer already active near the gene could mark both sites. In the first case, a nearby control could absorb a real ERV effect. In the second, counting only ERVs could attribute pre-existing activity to a fortuitous insertion.

Both directions are biologically plausible. At individual trophoblast loci, perturbations implicate specific retroviral elements in regulation [16,17,18]. Conversely, an LTR can adopt the activity of a neighboring enhancer, as shown in mouse limb development [19]. Studies of circadian enhancers and disrupted chromatin domains likewise implicate the surrounding genome in transposon activity [20,21].

The high peak-sharing fraction applies only where both sites were marked. When we required proximity to acetylation maxima, nearly all the remaining point estimate came from pairs distinguishing the sites in both species. A maximum is an assay feature, however, and the few remaining hits support a wide range of effects. Neither scoring rule identifies the DNA responsible for activation.

### Recurrence at a gene and at a site

Frost and colleagues identified 12 neighborhoods that suggest regulatory convergence [1]. Our overlap benchmark leaves the functional evidence at individual loci intact. Barth and colleagues found that 96 of 870 shared enhancer targets showed redundancy in both species, more than expected by chance [22]. Their comparison asked whether the same genes repeatedly acquire redundant enhancers. Here, we ask how much of a cross-species association distinguishes a sequence class within the same gene neighborhoods.

A positive result at a particular locus and a small genome-wide contrast can thus coexist.

Shifting genomic intervals locally tests positional specificity [23]. Our paired comparison also establishes which species supplies the positional information. It permits unrelated insertions near orthologs, whereas tests of syntenic elements follow corresponding sites [24].

<!-- col -->

### Why measurement and scale matter

Fewer positive calls could account for the decrease in absolute recurrence in B6. Retaining 225 of the original 1,966 mouse positives at random gave an expected excess of 0.44 per 1,000 (central 95% of 10,000 draws, −0.39 to 1.32), encompassing the observed 0.86. Random loss cannot explain the new positive calls or the change in peak widths. Line and processing changed together. The human comparisons reuse CT27.

The dependence structure matters too. Rotating mouse calls within chromosome and stratum gave a two-sided *P* of 0.0206 for the matched contrast. Rotation removes shared regional activity in both arms. Resampling linked gene pairs preserves that agreement and yields an interval spanning zero. The simulation explains why even a well-estimated absolute difference can arise under equal responses to activation.

### Limits of the evolutionary inference

Resampling linked windows captures dependence within two genomes. It cannot measure variation among biological replicates. Coarse adjustment can leave residual differences in gene density, expression and regional activity. Local nonrepeat activity may partly encode the comparator. Removing it also leaves more regional heterogeneity. Read mapping at young repeats remains difficult even after mappability matching.

Transposon associations vary across cell types [25]. A recent preprint compares ERV transcription in six mammalian placentae [26]. Establishing trophoblast specificity here would require matched nonplacental data. Independent lines with harmonized processing and finer spatial resolution could test whether both species consistently distinguish ERVs. A distance series would require new matching criteria to separate distance from promoter geometry.

Finally, a failed alignment cannot establish ancestral absence. Dating an insertion would still leave the timing of regulatory recruitment open. Independent promoter recruitment at the endometrial prolactin locus illustrates the stronger evidence available when lineage history and transcriptional function can be linked [27].

<!-- wide -->

**Only 20 of 9,176 matched pairs distinguished the sites in both species. The evidence supports regional recurrence while leaving the extent of independent ERV recruitment unresolved.**

<!-- next -->

## Methods

### Study design and analysis history

We reanalyzed public genomic annotations and processed chromatin data. We inspected the published panel and the broad 50 kb screen during protocol development. Assay comparisons, local controls and localization followed that inspection. We fixed those definitions before acquiring the data again.

The partition, balanced rematching, alternative association scale and additional three-mark profiles were motivated by the initial results. We specified their rules before scoring each extension. We crossed matching and assay choices after inspecting them separately. This exploratory study had no prospective preregistration. The supplement details sensitivity analyses and computational checks.

### Reconstructing the published comparison

We applied the original one-to-one filter to nonempty stable identifiers in the authors’ BioMart table before joining both SeqMonk tables [1,5]. We preserved multiple rows in the reconstruction. An interval had to lie strictly within 50,000 bp of the strand-specific gene boundary in each species. We compared pairs and distances with Supplementary Table 3 of Frost et al., checked the threshold within two bases and removed every multiply joined pair for downstream analysis.

### Eligible gene neighborhoods

We used autosomal protein-coding genes in GENCODE v38 (hg38) and M25 (mm10) [28,29,30]. We stripped identifier versions, converted one-based closed coordinates to zero-based half-open intervals and used the strand-specific outer gene boundary as the TSS. We selected RepeatMasker long terminal repeat fragments of at least 100 bp in the ERV1, ERVK and ERVL families, excluding MaLR [31,32]. For even lengths we used the lower central base.

We excluded points within 2 kb of any gene or transcript start, including the boundary. We assigned each remaining point to the nearest coding start across all autosomes, rejecting ties and shared starts. Eligibility required an assigned midpoint strictly within 50 kb of each ortholog. We repeated the analysis at 25 and 100 kb. We scored each gene once if any qualifying fragment was marked, irrespective of how many fragments or insertions it represented. Genes without an opportunity were ineligible.

<!-- col -->

### Chromatin and background activity

The discovery data comprise cleavage under targets and tagmentation (CUT&Tag) peak sets for human CT27 and mouse EGFP trophoblast stem cells [1,33]. We excluded differentiated cells. Each species had one processed call set per mark. We called a midpoint marked if it fell in H3K27ac and H3K4me1 peaks and outside H3K4me3 peaks. These marks indicate enhancer-like chromatin. Unmarked sites can include undetected signals.

We measured local nonrepeat activity with H3K27ac peak midpoints outside all RepeatMasker intervals, applying the same chromatin and assignment rules. In each species we grouped fragment counts as 1, 2–4 or at least 5, recorded any nonrepeat activity and split the published expression measurement above −1 on its original scale. This cut served only as a covariate. Crossing the categories in both species defined the strata.

### Conditional overlap and excess

Within each stratum *s*, let N_s be the number of eligible pairs, H_s and M_s the positive human and mouse counts, and O_s the observed overlap. Under conditional independence the expected overlap is H_s M_s / N_s. We summed the differences and expressed the excess per 1,000 eligible pairs, where *N* is the total across strata.

> R = (1,000 / N) Σ_s (O_s − H_s M_s / N_s)

We convolved the fixed-margin hypergeometric probability distributions. Two-sided probabilities equal twice the smaller inclusive tail, capped at one. Exponential tilting gave the common conditional odds ratio and equal-tail inversion gave 95% confidence limits. Conditional power was the chance of crossing the upper 2.5% rejection threshold at an odds ratio of two. This model assumes exchangeability within strata and independence across strata.

### Paired nonrepeat sites

For each ERV we tried offsets of 2, 3, 4 and 5 kb in order, starting to the right for even midpoints and left for odd ones. We took the first unused nonrepeat position assigned to the same gene under identical distance and promoter exclusions. We ignored chromatin labels, retained genes with matches in both species and rebuilt count strata from retained fragments.

<!-- next -->

## Positional specificity and uncertainty

### Partitioning the paired contrast

We calculated *D* as ERV excess minus control excess on the same pairs and strata, with separate margins. Each gene could mark ERVs alone (E), controls alone (C), both (B) or neither. Calls in B need not come from the same match. Let rXY denote the excess for human state X and mouse state Y, computed like *R* over all matched pairs.

> D = (rEE − rCC) + (rEB − rCB) + (rBE − rBC)

The first term measures concordant exclusive calls. The other terms require B in one species. The B-by-B cell cancels, and opposite preferences yield neither joint positive. To include opposite preferences we also calculated 1,000 times the mean product of stratum-centered preferences, coding E as +1, C as −1 and ties as zero.

### Peak identity and local controls

We checked whether one peak for each activating mark covered both sites. As a diagnostic we recoded such jointly positive matches as unmarked at both positions, retaining all opportunities and recomputing gene calls. For localization we required a marked midpoint within its H3K27ac peak and within 500 bp of a maximum-signal span no wider than 250 bp. Field 6 of the SEACR output can include tied maxima [34].

We rematched from the regional cohort using 201 bp windows without ambiguous bases or blacklist overlap and with both centers covered by the Umap 100-mer track [35,36]. We searched both directions in 100 bp steps at 2–5 and 10–25 kb. Controls had to share the assigned gene and differ by at most 5 kb in absolute TSS distance and 0.05 each in GC and Umap-covered fraction. A deterministic greedy match without replacement favored balance, ignoring activity. We flagged absolute standardized differences above 0.10. We compared procedures and distances at identical fragments separately.

### Alternative chromatin profiles

We substituted three processed mouse C57BL/6 (B6) CUT&Tag profiles, three human CT27 chromatin immunoprecipitation sequencing (ChIP-seq) profiles or both [6,7,8,9]. We held fragment positions, expression and discovery nonrepeat background fixed. The acetylation-only analysis used a common callable frame [2,10,11,12].

<!-- col -->

### Alignment and contact evidence

We screened rhesus macaque and rat for short gaps, then mapped 150 bp flanks reciprocally to a sister species, a deeper relative, the other focal species and dog [13]. We required concordant boundaries, orientation and annotation for provisional presence and a short gap-free interval without a repeat for provisional absence. We left ambiguous states unknown. We also examined human stem-cell promoter contacts at 5 and 10 kb [14,15]. Table S6 and the accompanying methods give the mapping and contact criteria.

### Resampling and calibration

We linked overlapping 50 kb-radius windows transitively on either genome and resampled whole components, refitting margins. We used 2,000 draws for the regional estimate and 10,000 paired draws for *D*. Intervals use the 2.5th and 97.5th percentiles. Within cohorts we linked retained pairs. For panel comparisons we restricted weights from the complete regional cohort to the relevant pairs.

We constructed exploratory simultaneous intervals using the 95th percentile of the largest absolute centered bootstrap deviation divided by its bootstrap standard deviation. We treated the four original-control estimates and the four changes at identical fragments as separate families. Neither band covers all sensitivity analyses.

For disjoint windows we ordered pairs by a fixed-seed SHA-256 hash of the human gene identifier and retained starts at least 100 kb from every previously retained start on that chromosome in both genomes. We deleted individual chromosomes and cyclically shifted stratum-centered mouse outcomes in genomic order within chromosome and stratum, keeping paired outcomes together.

We estimated the ratio of conditional odds ratios with joint component-based standard errors and simulated equal per-label responses to regional activation (Tables S4 and S9). We report 95% intervals throughout. These scenarios illustrate specific dependencies. They cannot guarantee calibration under all patterns of spatial correlation. We performed no discovery tests of individual genes or pathways and selected no panel or scale by interval exclusion.

<!-- wide -->

### Data, code and declarations

The [numerical archive](https://github.com/sdelandtsheer/Exp2_Codex/blob/main/manuscript/Additional_file_2.zip) contains gene records, estimates, source identifiers and checksums. The [code archive](https://github.com/sdelandtsheer/Exp2_Codex/blob/main/manuscript/Additional_file_3.zip) and [repository](https://github.com/sdelandtsheer/Exp2_Codex) contain the analysis programs and instructions. Original files remain with the cited providers. OpenAI Codex assisted source screening, implementation, diagnostics, graphics and drafting. We checked hashes and compared independent implementations. Cached replays matched 26 original and 35 revision outputs.

We thank the original investigators and data providers. This secondary analysis involved no new recruitment, tissue collection, animal procedures or identifiable data. Consent for publication is inapplicable. No new ethics approval or waiver is claimed. Institutional requirements, authorship, affiliations, contact details, contributions, final approval, funding and competing interests await author confirmation.

<!-- next -->

## References

1. [Frost JM, Amante SM, Okae H et al. Regulation of human trophoblast gene expression by endogenous retroviruses. Nat. Struct. Mol. Biol. 30, 527-538 (2023).](https://doi.org/10.1038/s41594-023-00960-6)
2. [Chuong EB, Rumi MAK, Soares MJ et al. Endogenous retroviruses function as species-specific enhancer elements in the placenta. Nat. Genet. 45, 325-329 (2013).](https://doi.org/10.1038/ng.2553)
3. [Sun M-A, Wolf G, Wang Y et al. Endogenous Retroviruses Drive Lineage-Specific Regulatory Evolution across Primate and Rodent Placentae. Mol. Biol. Evol. 38, 4992-5004 (2021).](https://doi.org/10.1093/molbev/msab223)
4. [Oomen ME, Torres-Padilla ME. Jump-starting life: balancing transposable element co-option and genome integrity in the developing mammalian embryo. EMBO Rep. 25, 1721–1733 (2024).](https://doi.org/10.1038/s44319-024-00118-5)
5. [Branco Laboratory. Comparative analysis of human trophoblast ERVs. Accessed 17 Dec 2026.](https://github.com/MBrancoLab/Frost_2022_hTroph/tree/11ce0d60767bc31f8ecf5ed7e5373c0f1cfcf983)
6. [Amante SM, Vignola ML, Pulver C et al. IAP retrotransposons contribute to the transcriptional diversity of the murine placenta. Life Sci. Alliance 10, e202603923 (online 4 Nov 2026, Jan 2027 issue).](https://doi.org/10.26508/lsa.202603923)
7. [NCBI GEO. Series GSE316712. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316712)
8. [Kim M, Jang YJ, Lee M et al. The transcriptional regulatory network modulating human trophoblast stem cells to extravillous trophoblast differentiation. Nat. Commun. 15, 1285 (2024).](https://doi.org/10.1038/s41467-024-45669-2)
9. [NCBI GEO. Series GSE212265. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212265)
10. [Kim M, Adu-Gyamfi EA, Kim J et al. Super-enhancer-associated transcription factors collaboratively regulate trophoblast-active gene expression programs in human trophoblast stem cells. Nucleic Acids Res. 51, 3806-3819 (2023).](https://doi.org/10.1093/nar/gkad215)
11. [NCBI GEO. Series GSE208361. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208361)
12. [NCBI GEO. Series GSE42207. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42207)
13. [UCSC Genome Browser. Genome assemblies, chains and comparative mapping resources. Accessed 17 Dec 2026.](https://hgdownload.soe.ucsc.edu/downloads.html)
14. [Varberg KM, Dominguez EM, Koseva B et al. Extravillous trophoblast cell lineage development is associated with active remodeling of the chromatin landscape. Nat. Commun. 14, 4826 (2023).](https://doi.org/10.1038/s41467-023-40424-5)
15. [NCBI GEO. Series GSE237677. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237677)
16. [Todd CD, Deniz Ö, Taylor D et al. Functional evaluation of transposable elements as enhancers in mouse embryonic and trophoblast stem cells. eLife 8, e44344 (2019).](https://doi.org/10.7554/eLife.44344)
17. [Anwar R, Pande A, Singh M et al. ERV3-MLT1 provides cis-regulatory elements for human placental functioning and are commonly dysregulated in human-specific preeclampsia. Genome Biol. 26, 364 (2025).](https://doi.org/10.1186/s13059-025-03821-1)
18. [Singh M, Qu Y, Pande A et al. Endogenous retroviral elements LTR8B and MER65 rewire PSG9 regulation to control trophoblast syncytialization and pre-eclampsia risk. Genome Biol. 27, 73 (2026).](https://doi.org/10.1186/s13059-026-03944-z)
19. [Glaser J, Cova G, Fauler B et al. Enhancer adoption by an LTR retrotransposon generates viral-like particles, causing developmental limb phenotypes. Nat. Genet. 57, 1766–1776 (2025).](https://doi.org/10.1038/s41588-025-02248-5)
20. [Judd J, Sanderson H, Feschotte C. Evolution of mouse circadian enhancers from transposable elements. Genome Biol. 22, 193 (2021).](https://doi.org/10.1186/s13059-021-02409-9)
21. [Wong EWP, Sahin M, Yang R et al. Disruption of TAD hierarchy promotes LTR co-option in cancer. Nat. Genet. 57, 1754–1765 (2025).](https://doi.org/10.1038/s41588-025-02239-6)
22. [Barth NKH, Li L, Taher L. Independent transposon exaptation is a widespread mechanism of redundant enhancer evolution in the mammalian genome. Genome Biol. Evol. 12, 1–17 (2020).](https://doi.org/10.1093/gbe/evaa004)
23. [Gel B, Díez-Villanueva A, Serra E et al. regioneR: an R/Bioconductor package for the association analysis of genomic regions based on permutation tests. Bioinformatics 32, 289–291 (2016).](https://doi.org/10.1093/bioinformatics/btv562)
24. [Du AY, Chobirko JD, Zhuo X et al. Regulatory transposable elements in the encyclopedia of DNA elements. Nat. Commun. 15, 7594 (2024).](https://doi.org/10.1038/s41467-024-51921-6)
25. [Hyacinthe J, Bourque G. Transposable elements impact the human regulatory landscape through cell type specific epigenomic associations. Nat. Commun. 17, 8212 (2026).](https://doi.org/10.1038/s41467-026-74920-1)
26. [Bi X, Liang J, Sun Y et al. Activation of endogenous retroviruses characterized the placental diversification across mammals. bioRxiv preprint (2026).](https://doi.org/10.64898/2026.12.06.771812)
27. [Emera D, Casola C, Lynch VJ et al. Convergent evolution of endometrial prolactin expression in primates, mice, and elephants through the independent recruitment of transposable elements. Mol. Biol. Evol. 29, 239–247 (2012).](https://doi.org/10.1093/molbev/msr189)
28. [Frankish A, Diekhans M, Jungreis I et al. GENCODE 2021. Nucleic Acids Res. 49, D916-D923 (2021).](https://doi.org/10.1093/nar/gkaa1087)
29. [GENCODE. Human release 38. Accessed 17 Dec 2026.](https://www.gencodegenes.org/human/release_38.html)
30. [GENCODE. Mouse release M25. Accessed 17 Dec 2026.](https://www.gencodegenes.org/mouse/release_M25.html)
31. [UCSC Genome Browser. RepeatMasker annotations for hg38. Accessed 17 Dec 2026.](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz)
32. [UCSC Genome Browser. RepeatMasker annotations for mm10. Accessed 17 Dec 2026.](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz)
33. [NCBI GEO. Series GSE200761. Accessed 17 Dec 2026.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200761)
34. [Meers MP, Tenenbaum D, Henikoff S. Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. Epigenetics Chromatin 12, 42 (2019).](https://doi.org/10.1186/s13072-019-0287-4)
35. [Karimzadeh M, Ernst C, Kundaje A et al. Umap and Bismap: quantifying genome and methylome mappability. Nucleic Acids Res. 46, e120 (2018).](https://doi.org/10.1093/nar/gky677)
36. [Amemiya HM, Kundaje A, Boyle AP. The ENCODE Blacklist: Identification of Problematic Regions of the Genome. Sci. Rep. 9, 9354 (2019).](https://doi.org/10.1038/s41598-019-45839-z)
