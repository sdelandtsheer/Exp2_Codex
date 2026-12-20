# Technical supplement

## Table S1. Reproduction of the published panel

We compared Supplementary Table 3 from Frost et al. [1] with the original selected-family intervals and strand-aware SeqMonk coordinates. The element labels and distances below are source-panel measurements. They differ in definition from the midpoint calls in the expanded analysis. Both species’ stable IDs are supplied in the source tables.

| Human | Element | bp | Mouse | Element | bp |
|---|---|---|---|---|---|
| SLC44A3 | MER41A | 37442 | Slc44a3 | RLTR13D5 | 5834 |
| MYOF | MER31A | 43949 | Myof | RLTR13B3 | 24127 |
| THRSP | LTR7C | 16975 | Thrsp | RLTR13B3 | 45277 |
| KCTD14 | LTR7C | 617 | Kctd14 | RLTR13B3 | 11673 |
| BCAT1 | LTR23 | 2727 | Bcat1 | RLTR13B1 | 4711 |
| SRGAP1 | MER21A | 40773 | Srgap1 | RLTR13B1 | 33891 |
| IGSF23 | MER41B | 20645 | 2210010C17Rik | RLTR13B3 | 21483 |
| KRCC1 | MER41B | 37130 | Krcc1 | RLTR13B1 | 4198 |
| HIGD1A | MER41A | 3074 | Higd1a | RLTR13D5 | 22361 |
| ZFP42 | MER39 | 25934 | Zfp42 | RLTR13D5 | 38203 |
| TRIM27 | MER41A | 1275 | Trim27 | RLTR13B3 | 40558 |
| LY6E | MER21A | 786 | Ly6e | RLTR13B1 | 48652 |

All 24 distances matched the published worksheet. THRSP and KCTD14 share an element in each genome. Thus the 12 genes need not represent 12 distinct regulatory events. ZFP42 is a historical example and receives no special weight in the screen.

### Distance thresholds and source multiplicity

| Source | N | H | M | Joint | Expected | OR | P |
|---|---|---|---|---|---|---|---|
| Raw, 50 kb | 15341 | 658 | 351 | 12 | 15.055 | 0.786 | 0.509 |
| 10 kb | 15288 | 162 | 65 | 1 | 0.689 | 1.462 | 1.000 |
| 25 kb | 15288 | 341 | 157 | 4 | 3.502 | 1.148 | 0.931 |
| 50 kb | 15288 | 652 | 351 | 12 | 14.969 | 0.791 | 0.524 |
| 100 kb | 15288 | 1251 | 713 | 52 | 58.344 | 0.878 | 0.417 |

Only the first row retains multiple joins. H and M count positive genes on each side. The one-stratum hypergeometric calculations are descriptive. No threshold was selected on the basis of its probability.

<!-- next -->

## Table S2. Regional sensitivity estimates

| Comparison | Pairs | Joint | Expected | OR | 95% limits | Model P |
|---|---|---|---|---|---|---|
| Primary, 50 kb | 9678 | 254 | 216.67 | 1.62 | 1.29–2.02 | 2.62e-05 |
| 25 kb | 8350 | 128 | 94.70 | 2.01 | 1.51–2.66 | 1.47e-06 |
| 100 kb | 10000 | 377 | 337.66 | 1.49 | 1.22–1.82 | 8.62e-05 |
| Remove expression | 9678 | 254 | 210.24 | 1.75 | 1.40–2.18 | 8.47e-07 |
| Ac without H3K4me1 | 9678 | 297 | 255.72 | 1.57 | 1.28–1.93 | 1.71e-05 |
| Original families | 64 | 2 | 1.33 | ∞ | 0.05–∞ | 0.667 |
| Thin windows | 5843 | 168 | 142.98 | 1.65 | 1.24–2.18 | 0.000494 |
| Remove ZFP42 | 9677 | 253 | 215.99 | 1.61 | 1.28–2.02 | 3.04e-05 |
| Half coverage | 9678 | 254 | 216.67 | 1.62 | 1.29–2.02 | 2.62e-05 |
| Longest transcript | 9773 | 262 | 224.97 | 1.61 | 1.28–2.01 | 3.17e-05 |
| Merged fragments | 9694 | 257 | 218.72 | 1.64 | 1.31–2.06 | 1.46e-05 |
| Shared starts | 9696 | 256 | 217.00 | 1.65 | 1.31–2.06 | 1.16e-05 |
| CUT&Tag Ac only | 9669 | 347 | 298.62 | 1.59 | 1.31–1.93 | 2.48e-06 |
| ChIP Ac only | 9669 | 487 | 439.81 | 1.27 | 1.11–1.47 | 0.000793 |
| CUT&Tag Ac, thin | 5839 | 218 | 193.72 | 1.45 | 1.13–1.86 | 0.00302 |
| ChIP Ac, thin | 5839 | 302 | 273.57 | 1.27 | 1.06–1.52 | 0.01 |

Ac without H3K4me1 retains the H3K4me3 veto. The last four rows require only acetylation. For the original families the estimate is unbounded at the upper support limit. Probabilities are two-sided and unadjusted. No locus or pathway discovery tests were performed.

### Annotation and assay checks

We used the longest protein-coding transcript by summed exon length with stable ID tie breaking. We also assigned coincident starts jointly, or merged overlapping and nearby same-label, same-strand fragments separated by at most 100 bp before filtering on length. Half coverage required at least 50% coverage for each activating mark and less than 50% for H3K4me3. One mouse fragment gained a positive call, with no gene-level change.

We tested all 83606 human points in hg38. Mapping 138176 mouse midpoints from mm10 to mm9 excluded 132 unaligned points and 251 on unsupported chromosomes. We read the original mouse broad peaks in mm9 (GSM1035380) and used GSE208361 human H3K27ac calls. Common-frame results compare both assays on identical opportunities.

### Regional excess under different three-mark profiles

| Profile | Joint | Expected | Excess per 1,000 | Change from discovery (95% interval) |
|---|---|---|---|---|
| Discovery | 254 | 216.67 | 3.86 | — |
| B6 mouse | 35 | 26.68 | 0.86 | −3.00 (−4.86 to −1.06) |
| CT27 ChIP | 320 | 257.18 | 6.49 | 2.63 (0.26 to 4.77) |
| Both | 49 | 31.46 | 1.81 | −2.05 (−4.11 to 0.04) |

> Each comparison uses 9,678 ortholog pairs. Changes use shared regional bootstrap draws and unrounded values. Table S8 gives the corresponding contrasts for matched ERVs and controls.

<!-- next -->

## Local controls and spatial dependence

### Table S3. Paired gene states

| Human / mouse | Neither | Control only | ERV only | Both | Total |
|---|---|---|---|---|---|
| Neither | 6615 | 281 | 249 | 1294 | 8439 |
| Control only | 77 | 6 | 2 | 40 | 125 |
| ERV only | 100 | 4 | 8 | 49 | 161 |
| Both | 243 | 26 | 28 | 154 | 451 |
| Total | 7035 | 317 | 287 | 1537 | 9176 |

Each cell counts ortholog pairs. A gene is positive if any position in the corresponding set is positive. Both means at least one of each, which need not involve the same fragment–control pair. The central four cells carry directional information in both species.

Within the 20 pairs that marked only one class in each species, eight favored ERVs twice against 7.17 expected. The expectation of 6.07 in Fig. 3b instead uses all 9,176 matched pairs before conditioning on exclusive calls. In the restricted test, conditional support was 6–8, with a boundary estimate and two-sided P = 0.67. Different genes contribute ties by absence or ties by joint activity. Discarding both kinds of ties changes the target population.

### Peak identity and localization

Among 779 jointly marked human position pairs, 770 shared one H3K27ac peak and 778 shared one H3K4me1 peak. The intersection was 769. Among 3346 mouse pairs the corresponding counts were 3309, 3343 and 3309. Of 7764 human and 15310 mouse autosomal acetylation peaks, 807 and 696 had maximum spans longer than 250 bp. Localized calls retained 194 human and 523 mouse positive genes for ERVs and 115 and 445 for nonrepeat positions.

### Linked-component and rotation diagnostics

We joined starts less than 100 kb apart on either assembly and took transitive closure. The regional screen had 4911 components with at most 21 pairs. Matching gave 4941 components with at most 15 pairs. The initial 2000-draw paired interval was −0.06 to 3.64 per 1000. The 10000-draw interval used the same resampled components across adjustments and localization.

For 9999 rotations within mouse chromosome and stratum, 9287 screen pairs and 8785 matched pairs could move. Centered two-sided plus-one probabilities were 0.0001 and 0.0206. Dropping immobile records and refitting gave 0.0001 and 0.0178. Rotation breaks shared regional activation in both arms. It cannot determine whether their paired difference excludes zero under a shared background.

## Calibration under regional activation

Each scenario used 1000 datasets, retaining empirical strata and genomic components. For the regional test we sampled fixed-margin overlaps or generated binary pairs with the specified odds ratio and empirical marginal probabilities. Blocked draws used a common uniform variable within a component with probability 0.5 per record and species. The shared-state scenario used correlated component signs instead. These scenarios illustrate sensitivity to spatial dependence. We did not fit the spatial parameters.

<!-- next -->

### Table S4. Regional and paired calibration

| Test | Scenario | Target | Mean | Coverage | Reject ref. |
|---|---|---|---|---|---|
| OR | Fixed null | 1.000 | 1.012 | 95.4% | 4.6% |
| OR | Fixed OR 2 | 2.000 | 2.015 | 95.8% | 100.0% |
| OR | Independent | 1.000 | 1.004 | 95.4% | 4.6% |
| OR | Blocked null | 1.000 | 1.004 | 95.5% | 4.5% |
| OR | Equal rates, blocked | 1.000 | 1.002 | 94.5% | 5.5% |
| OR | Shared regional state | 1.500 | 1.514 | 96.6% | 93.7% |
| OR | Blocked OR 2 | 2.000 | 2.019 | 96.6% | 100.0% |
| D | Independent | 0.000 | −0.012 | 94.1% | 5.9% |
| D | Blocked | 0.000 | −0.002 | 95.4% | 4.6% |
| D | Shared, equal rates | 0.000 | −0.035 | 93.9% | 6.1% |
| D | Shared, unequal rates | 0.577 | 0.577 | 95.6% | 9.8% |
| D | ERV OR 2 | 2.890 | 2.803 | 94.5% | 88.1% |
| D | ERV OR 2, blocked | 2.890 | 2.846 | 92.8% | 88.0% |

Targets are conditional odds ratios or differences D per 1000. Coverage refers to the generating target. Reference rejection uses OR = 1 or D = 0. The independent null and shared background with equal arm rates have true D = 0. The shared unequal case has a nonzero target despite identical activation weights.

For each species and stratum, we multiplied the four state probabilities by 1 + z tanh(α + 0.9k), where k counts positive arms and z is a component sign. We chose α for normalization. Signs had correlation 0 or 0.8 between species. Averaging over signs preserves local concordance. We derived population targets by summing joint state probabilities and used 2000 paired resamples per dataset. Checks with 10000 resamples changed one coverage classification among 600.

Model reliability required target rejection at most 7.5% and coverage at least 90%. Fixed-margin power at OR 2 exceeded 99.9%. Inverting the rejection region gave 80% power at OR 1.39. The paired detectable shift assumes the interval distribution translates without changing shape. These checks do not calibrate a causal interpretation.

## Masking, matching and held-out predictions

We screened 201 bp windows centered on ERVs and controls. Each had to lie inside the assembly with no ambiguous bases or ENCODE blacklist v2 overlap [36]. We required the central base to lie in the Umap 100-mer single-read track [35] and computed GC fraction and the proportion of covered bases across the window. This proxy measures whether some unique read can cover a base. It cannot reproduce the actual paired 150 bp discovery reads or differences in trimming, mismatches and alignment filters.

At each eligible fragment we considered 10–25 kb offsets in 500 bp steps or midpoints of LINE, SINE and DNA transposon annotations at least 100 bp long. We retained the gene, excluded promoter-proximal points and disallowed reuse. For farther nonrepeat controls we excluded all repeats. Calipers were 5 kb for absolute TSS distance and 0.05 each for GC and mappability. Other transposons additionally required length within 20%. We minimized summed differences divided by their calipers and broke ties by genomic position. Matching preceded outcome evaluation.

<!-- next -->

### Table S5. Marginal standardized differences

| Comparator | Species | Sites | TSS | GC | Umap | Length |
|---|---|---|---|---|---|---|
| Near | Human | 51284 | 0.007 | 0.475 | −0.003 | — |
| Near | Mouse | 71337 | 0.005 | 0.249 | −0.135 | — |
| Farther | Human | 6989 | 0.083 | 0.054 | −0.026 | — |
| Farther | Mouse | 9524 | 0.028 | 0.022 | −0.005 | — |
| Other TE | Human | 20482 | 0.003 | 0.014 | −0.000 | 0.054 |
| Other TE | Mouse | 25802 | 0.004 | 0.009 | 0.002 | 0.037 |

Difference of site means (ERV minus comparator) divided by the root mean of the two variances. Absolute differences above 0.10 triggered a confounding warning. Site counts refer to the retained bilateral subsets. Length is defined only for the repeat comparator.

For 9069 callable pairs, we used separate ridge logistic regressions by species and arm. Five outer folds kept linked 100 kb-radius neighborhoods together. Three inner folds selected inverse penalties from 0.01, 0.1, 1 and 10 using log loss. Predictors included count, divergence, length, coding-start density, local ERV bases, flanking activity, distance, GC, Umap, expression and local nonrepeat activity. We standardized in training folds. Mean products of held-out residuals multiplied by 1000 were 3.50 for ERVs and 2.63 for controls. Predictions are sensitivity estimates.

## Alignment criteria and partial histories

The short-gap screen tested four flanking bases 50 and 150 bp outside each boundary plus the midpoint. Flanks had to map uniquely and collinearly on one chain with 85–115 bp between each outer and inner probe. A missing midpoint with 60–140 intervening bases qualified. A midpoint on the same chain qualified as aligned. Other cases remained unresolved. These probes select a narrow subset that can miss insertions preceding the split from the sister species.

We separately projected both 150 bp flanks, requiring at least 120 aligned bases per flank, unique chain support, aligned inner endpoints, preserved order and orientation, and reciprocal return within 20 bp. Gap overlaps were excluded. We required exactly one overlapping annotation with the same repeat label, orientation and boundaries within 20 bp for provisional presence. We treated an interval of at most 20 bp without an overlapping repeat or assembly gap as provisionally empty. Conflicting and nested calls remained unknown.

### Table S6. Provisional states after reciprocal mapping

| Focal | Target | Returned | Compatible | Empty | Unknown |
|---|---|---|---|---|---|
| hg38 | rheMac10 | 41534 | 26197 | 1 | 36502 |
| hg38 | calJac3 | 23619 | 12209 | 6 | 50485 |
| hg38 | mm10 | 1256 | 91 | 3 | 62606 |
| hg38 | canFam3 | 4351 | 1139 | 21 | 61540 |
| mm10 | rn6 | 23485 | 6788 | 54 | 76424 |
| mm10 | cavPor3 | 812 | 72 | 4 | 83190 |
| mm10 | hg38 | 1059 | 115 | 13 | 83138 |
| mm10 | canFam3 | 636 | 56 | 10 | 83200 |

Counts refer to 62700 hg38 and 83266 mm10 primary fragments. Unknown includes failed projections. Returned counts precede assembly-gap and annotation checks. Compatible annotations are possible homologs, subject to family naming and incomplete assemblies.

<!-- next -->

### Inferring possible gains and losses

We grouped human with rhesus and then marmoset, and mouse with rat and then guinea pig, with dog outside both. We enumerated internal states for each observed pattern with free root state and unknown terminals unconstrained. Loss cost was one and gain costs were 1, 2 and 5. We retained all minimum-cost origins. Across both sides, 18 pairs had classifiable sister and deeper-relative evidence on a fragment per side. No pairs had all four comparison states assigned on both sides. No independent taxonomic verification of family age or complete nested-insertion resolution was available. No locus was promoted to a supported separate gain.

Rebuilding opportunity bins using provisional sister states retained 3767 pairs with 41 joint positives versus 32.45 expected (odds ratio 1.616, 95% limits 0.997–2.578, power 79.3% at twofold odds). The deeper tier had no variable overlap and the complete tier had no denominator. These are mapping sensitivities. They cannot distinguish gains from losses.

## Reproducibility and evidence boundaries

### Source and sample audit

GSE200761 is a subseries of GSE200763. We used the human GSM6043313–18 and mouse GSM6043321–26 panels. Some mouse sample descriptions repeat human processing text. We relied on the species-specific builds in the primary methods [1] and verified chromosome bounds in the BED and gene tables. Each mark has two sample records but a single processed call set per species. We could not estimate between-replicate variability from these files.

For ChIP we used human CT27 H3K27ac GSM7036266–67 (series peak file, hg38, MACS3) [10] and the mouse 129/Sv broad MACS calls (mm9, GSE42207) [2]. The three-mark substitutions below use GSE212265 and GSE316712. We had no fully independent human–mouse validation panel and no comparable nonplacental panel. Human GSE237677 loops came from the merged stem-cell call set in Supplementary Data 7a [14]. Its 5 and 10 kb subsets contain 4091 and 4503 loops. They are resolution subsets of one call set.

### Additional adjustment and contact support

For the annular covariate we divided counts of eligible nonrepeat peak midpoints by callable nonrepeat length. Peaks had to lie entirely in one 50–100 kb flank and avoid all original matched positions. We crossed presence of nonzero density with opportunity and expression bins. We kept linked 100 kb-radius neighborhoods together in the masked comparison and excluded missing denominators. This measure still uses the discovery assay.

At equal promoter-bin distance, 3812 human farther-control comparisons at 5 kb and 4651 at 10 kb separated all three bins. Neither arm had a called loop. With a 5 kb tolerance on physical distance, near controls gave four ERV links versus one control link at 5 kb, and five versus one at 10 kb. Multiple fragments reused links. We provide counts only. There was no replicated analysis of gene expression or promoter targeting.

### Computation and search history

Python 3.13.18, NumPy 2.3.5, pandas 2.2.3 and SciPy 1.17.0 were used. Seeds were 260616 for thinning and the initial audit, 20261216 for the paired audit and 2026121701 for simulation. After a certificate-chain error, we verified fresh input hashes with a public CA bundle. An offline rerun matched 26 deterministic outputs. PubMed, Crossref and Europe PMC searches were attempted on 17 December 2026. Europe PMC keyword retrieval failed. The search was targeted and cannot establish priority. A targeted update on 20 December 2026 covered enhancer redundancy, regional specificity, transposon co-option and comparative placental transcription. We used the abstract alone for the six-species preprint [26].

<!-- next -->

## Additional analyses of positional preference

### Components of the paired difference

For E, C and B defined in the article, the ERV indicator is the sum of membership in E and B. The control indicator uses C and B. The observed joint totals and the products of stratum margins expand linearly over the same cells. Subtraction cancels the shared B-by-B residual, although those pairs remain in the denominator. The signed preference covariance instead adds the E-by-E and C-by-C residuals and subtracts E-by-C and C-by-E. Thus concordant exclusive control calls enter with opposite signs in the two summaries.

### Table S7. Partition across three ways of scoring the same 9176 pairs

| Scoring | Both distinguish | Human only | Mouse only | D | 95% interval |
|---|---|---|---|---|---|
| Broad | 0.20 | 0.46 | 1.06 | 1.72 | −0.11 to 3.56 |
| Localized | 0.55 | 0.15 | −0.15 | 0.54 | −0.45 to 1.54 |
| Shared set aside | 0.84 | −1.16 | 0.13 | −0.19 | −1.93 to 1.60 |

> Values are signed excesses per 1000 gene pairs. The human-only and mouse-only components require both types marked in the other species. The final column gives the interval for the total. Full cell counts and intervals for each component are in The numerical archive (Additional file 2).

In each draw we recomputed all margins before calculating differences. We verified the reconstruction against the original broad and localized contrasts. Omitting nonrepeat activity in the original comparison gave D = 0.96 (−1.28 to 3.15). Retaining opportunity alone gave 0.72 (−1.65 to 3.02). The paired changes from full adjustment were −0.76 (−1.98 to 0.41) and −1.00 (−2.35 to 0.30), respectively.

### Control support and geometry

In the initial 500 bp grid analysis, the 3119 pairs with farther controls gave D = 0.14 (−2.09 to 2.43) with original near controls and 2.16 (−0.73 to 5.09) with farther controls. The 6561 pairs with other transposon controls gave 1.63 (−0.28 to 3.63) with near controls and −0.38 (−2.71 to 1.88) with other transposons. These comparisons retained original near matches as a condition of inclusion.

The revised 100 bp grid began with every regional opportunity. Per chromosome, we first assigned near and far controls together, processing fragments in increasing order of the smaller candidate count and then the sum of candidate counts. Ties used gene identifier and coordinates. We then assigned remaining near controls, starting with the fewest options. Position reuse was prohibited across distance groups. A greedy assignment can leave feasible global matches unused.

The cost summed absolute differences in GC base count divided by 10, Umap-covered bases divided by 10 and absolute start distance divided by 5000, weighted 5, 2 and 1. Within each chromosome, pass and arm we multiplied each term by 1.75 when its sign reinforced the cumulative imbalance, 0.25 when it reduced it and 1 for a zero sign or balance. Ties used the lower coordinate. Only the control center had to fall outside every repeat. Activity played no part in selection.

The rematched near cohort contained 50666 human and 68692 mouse site pairs. Maximum absolute standardized differences across GC, Umap and distance were 0.016 across positions and 0.029 across gene means. With near and far controls on the same fragments the maxima were 0.032 and 0.049. Among jointly marked near matches on the wider support, 626 of 645 human and 2754 of 2836 mouse matches shared both peaks. On the common support, a single acetylation peak spanned 98 of 102 human and 537 of 555 mouse jointly marked near matches. The corresponding farther counts were 1 of 12 and 111 of 236. Peak sharing and promoter geometry changed together.

<!-- next -->

## Measurement and matching choices

### Three-mark substitutions

For the mouse replacement, we used GSE316712 sample-level B6 stem-cell BED files GSM9458912–14, called on mm10 with GoPeaks [6,7]. We excluded differentiated cells and tissues. The associated work also reused the original GFP data. We selected the distinct B6 profiles. The number of marked midpoints fell from 5296 to 273 among 83266 candidates. The H3K4me1 median width declined from 7882 to 650 bp. Of the original 1966 positive genes, 1772 lost the call. Another 31 gained it.

For GSE212265, we used CT27 stem-cell profiles from GSM6522548–49, GSM7596519–20 and GSM6522558, with the associated input record GSM6522578 [8,9]. We used the processed hg38 peak intervals as provided. Moving the first coordinate one base earlier as a sensitivity check gave D = 3.00 for human replacement alone and 1.06 with both replacements. Control records do not establish which individual libraries were paired. A processed set for each mark does not yield independent gene calls for each biological replicate.

### Table S8. Paired changes under the alternate chromatin profiles

| Panel | R | Change in R | D | Change in D |
|---|---|---|---|---|
| Discovery | 3.86 | — | 1.72 | — |
| B6 mouse | 0.86 | −3.00 (−4.86 to −1.06) | 0.92 | −0.80 (−2.92 to 1.24) |
| CT27 ChIP | 6.49 | 2.63 (0.26 to 4.77) | 3.04 | 1.33 (−1.49 to 4.05) |
| Both | 1.81 | −2.05 (−4.11 to 0.04) | 1.06 | −0.66 (−3.08 to 1.56) |

> Parentheses give pointwise 95% intervals. Changes subtract discovery from the indicated panel. R uses all regional pairs. D uses the original controls.

We drew 4911 regional components with replacement 10000 times (seed 20261216) and restricted the weights for each comparison. Of these components, 4856 had at least one original matched pair. The original D interval using these links is −0.11 to 3.62. Clustering within matched pairs instead gives −0.11 to 3.56. An independent interval lookup reproduced 567732 site queries. Weighting and explicit replication of rows agreed within 0.0000000000001 across the first 12 draws.

### Common fragments and call prevalence

We intersected fragments using assigned gene and genomic position before recomputing binary outcomes, opportunity counts and strata. On the resulting 8786 pairs, within each panel the only change between the two near comparisons was the control location. The four paired changes used shared regional weights. The maximum absolute standardized bootstrap deviation was calculated separately for the four original contrasts and the four rematching changes. These bands do not control the error rate across the full study.

For uniform thinning, each originally positive mouse gene had retention probability 225/1966. Both the observed count and the conditional expectation are linear in the mouse indicators with fixed human indicators and fixed strata. Expected R is therefore the original R multiplied by that probability. We drew 10000 subsets without replacement within each draw (seed 2026121703). The simulated distribution is a reference for random loss only. The actual data include gains and selective retention.

### Changes in D after rematching at identical fragments

| Profile | Change per 1,000 | Pointwise 95% interval | Simultaneous 95% interval |
|---|---|---|---|
| Discovery | −0.04 | −1.76 to 1.56 | −2.15 to 2.07 |
| B6 mouse | −0.41 | −1.54 to 0.68 | −1.81 to 1.00 |
| CT27 ChIP | −2.40 | −4.74 to −0.17 | −5.30 to 0.51 |
| Both | 0.25 | −1.08 to 1.57 | −1.44 to 1.94 |

<!-- next -->

## Association on the odds ratio scale

We fitted each arm separately by exact conditional likelihood. The log ratio L is the difference of fitted log odds ratios. To define the corresponding population target in a simulation, let a and b denote the two marginal probabilities in a stratum and t the true joint probability. For log odds ratio β the fitted joint probability q lies between max(0, a + b − 1) and min(a, b) and satisfies the following relation.

q(1 − a − b + q) = exp(β)(a − q)(b − q).

The population β solves the equation obtained by summing stratum size times (t − q) and setting the sum to zero. At the estimated β we calculated derivatives of q with respect to a, b and β. For indicators H and M, the linearized score is HM − q minus the derivative with respect to a times (H − a) and the derivative with respect to b times (M − b). We divided by the summed size-weighted derivative with respect to β, summed by component and differenced arms. The variance is the sum of squared centered component contributions times G/(G − 1) for G components. This large-sample approximation accounts for estimation of both margins and dependence across arms.

We exponentiated normal limits for L and checked precision by 2000 shared bootstrap refits (seed 2026121702). All 2000 were finite for the broad comparison. The broad sandwich and bootstrap standard errors were 0.131 and 0.135. The table below reports target coverage under the same activation models used in Table S4, including a model that imposes an ERV odds ratio of two. In the equal-response model with unequal margins, the response depends on the number of labels marked, irrespective of label identity.

### Table S9. Calibration of the paired log odds ratio difference

| Endpoint | Scenario | Target ratio | Mean L | Coverage | Reject zero |
|---|---|---|---|---|---|
| Broad | Independent | 1.000 | −0.001 | 95.9% | 4.1% |
| Broad | Shared, equal | 1.000 | −0.004 | 94.0% | 6.0% |
| Broad | Shared, unequal | 0.971 | −0.029 | 96.0% | 4.6% |
| Broad | ERV odds ratio 2 | 1.388 | 0.329 | 93.8% | 73.5% |
| Localized | Independent | 1.000 | −0.007 | 94.2% | 5.8% |
| Localized | Shared, equal | 1.000 | −0.014 | 94.3% | 5.7% |
| Localized | Shared, unequal | 0.976 | −0.026 | 95.6% | 4.4% |
| Localized | ERV odds ratio 2 | 1.990 | 0.720 | 94.7% | 29.0% |

> Each row represents 1000 simulated datasets. The target ratio is exp(L) and the mean is on the log scale. Rejection tests L = 0. Coverage tests the population target. Four broad scenarios reuse the earlier simulation streams. The 8000 fits do not represent 8000 wholly new independent datasets. At 95% coverage the Monte Carlo standard error is about 0.7 percentage points.

### Interpretation and reproducibility

Regional association, paired excess and the association ratio address different questions. Their uncertainty estimates describe variation under the stated models and resampling schemes. None captures the full biological variation between lines. Additional file 2 contains the numerical tables for all three comparisons. Additional file 3 provides the fixed definitions and code. Sources are numbered as in the main manuscript.
