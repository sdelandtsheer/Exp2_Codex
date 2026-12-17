# Covariate-balanced rematching

These exploratory comparisons address the GC imbalance observed with the earlier nearby controls. The original conclusions remain unresolved. After rematching, all measured differences met the prespecified balance target. The intervals for the added excess at ERV positions include zero and allow effects of either sign.

## Results

R is the observed joint count minus its conditional expectation, scaled per 1,000 ortholog pairs. D is R at ERVs minus R at their controls. Intervals are exploratory percentiles from 10,000 resamples of linked genomic components, seed 20261216. All arms, readouts and adjustments within a cohort share the draws. Components join overlapping 50 kb neighborhoods in either genome and include transitive connections.

| Matched cohort | Pairs | R at ERVs | R at controls | D | 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Historical near, masks only | 9,069 | 4.38 | 2.59 | 1.79 | −0.14 to 3.65 |
| Historical near retained under calipers | 6,062 | 0.19 | 0.78 | −0.59 | −2.50 to 1.33 |
| Rematched near, widest support | 9,010 | 3.25 | 2.55 | 0.69 | −1.34 to 2.74 |
| Rematched near, same side only | 8,963 | 3.14 | 2.60 | 0.54 | −1.49 to 2.62 |
| Common support, near | 3,788 | 2.42 | 1.05 | 1.38 | −0.85 to 3.53 |
| Common support, far | 3,788 | 2.42 | 1.33 | 1.09 | −1.71 to 4.06 |

On common support the paired difference D(far) − D(near) was −0.29 per 1,000 (−2.87 to 2.61). The cohorts in other rows differ in sites or genes. Their numerical differences cannot isolate a GC effect. With the widest rematch, D was 0.05 after omitting the activity covariate and −0.10 after also omitting expression. The localized endpoint gave 0.67 (−0.30 to 1.64). Only 2, 0 and 1 common-support pairs were jointly positive at localized ERV, near and far sites respectively. The percentile intervals for such sparse counts may be misleading.

**Balance and geometry.** Original masked near controls had site-level GC standardized differences of 0.475 in human and 0.249 in mouse. The mouse Umap difference was −0.135. The rematched near GC differences were −0.000011 and 0.000293. Across GC, Umap and distance to the assigned start, maximum absolute standardized differences were 0.016 on widest support and 0.032 on common support. Across gene means they were 0.029 and 0.049, respectively. Filtering the historical placements by calipers alone brought the maximum site-level value to 0.058.

Far matching retained 39.1% of the original 9,678 pairs. All far controls were on the opposite side of the assigned transcription start site (TSS). Same-side positions separated by at least 10 kb cannot differ in absolute TSS distance by 5 kb or less. In contrast, 99.83% of common human near controls and 99.61% of mouse near controls remained on the ERV side. Median near and far separations were 3.2 and 17.9 kb in human, 3.1 and 17.1 kb in mouse. This design cannot separate changes in distance from crossing the TSS. It also favors ERVs closer to their gene start.

Among co-marked position pairs in the widest rematch, 626 of 645 human and 2,754 of 2,836 mouse pairs shared both a single H3K27ac interval and a single H3K4me1 interval. Shared peaks limit local discrimination even when measured covariates balance. K100 Umap is a proxy. Read-specific accessibility and unobserved chromatin differences remain potential confounders.

## Reproduction and tables

Run these commands from the project directory with the original project inputs. Only the revision folder receives outputs.

```powershell
.\.venv\Scripts\python.exe -B FreshStudy\revision\match\rematch.py
.\.venv\Scripts\python.exe -B FreshStudy\revision\match\score.py
.\.venv\Scripts\python.exe -B FreshStudy\revision\match\verify.py
```

- `freeze.json` fixes the activity-blind matching order, signed imbalance correction, calipers and analyses. Selection is deterministic and greedy. No claims of global optimality follow. Species-specific design JSONs record checksums, software versions and start and finish times. `scoring.json` records the design inputs and balance checksum before peak scoring.
- Each `*_design.tsv.gz` includes every candidate ERV in the primary cohort. Coordinates are zero-based. The 100 bp grid is relative to each ERV midpoint. Candidate controls require a nonrepeat center, the same unique nearest coding gene and promoter clearance. Each center must be uniquely mappable, with a 201 bp window free of blacklist and N bases. The GC and Umap columns count bases out of 201. The corresponding 0.05 caliper permits at most 10 bases difference. The assigned-TSS distance caliper is 5,000 bp. A point value of −1 denotes a missing placement. Ignore auxiliary fields for absent or ineligible placements.
- `site_flow.tsv` covers all source sites. Geometry incorporates distance and coding ownership, masks add promoter, repeat and accessibility checks, then GC and Umap calipers apply. `flow.tsv` tracks opportunities before and after requiring genes on both sides. The common subset uses exactly the same ERVs for both distances with no reuse across arms. Historical placements are analyzed separately. `balance.tsv` uses each site's paired difference averaged over sites or gene means and divided by the square root of the mean of the two sample variances. `geometry.tsv` details distances and side of TSS.
- `*_marks.tsv.gz` links to the design by source line, gene and chromosome. The codes e, n, f and o indicate ERV, near, far and historical control. Suffixes b and l indicate broad and localized calls. The latter require the broad call and an unambiguous SEACR H3K27ac maximum span of at most 250 bp within 500 bp of the point inside the parent peak. `sharing.tsv` counts shared acetylation peaks. `dual_sharing.tsv` requires sharing both activating peaks.
- `*_pairs.tsv.gz` gives the gene-level calls and components. Opportunity bins count 1, 2–4 and 5 or more retained ERVs in each species. Full adjustment adds expression above −1 and any original nonrepeat activity in each species. Stratum margins are refitted in every replicate. `counts.tsv`, `estimates.tsv` and `*_draws.npz` contain the margins, conditional expectations, estimates, paired changes and draws. `checks.tsv` records independent audits of the saved tables. All historical overlapping GC and Umap records matched the prior implementation. The verifier independently checked all point calls under the broad definition, every gene-level aggregation, the fitted statistics and first four draws against the earlier residual routine, every percentile and every paired distance difference.
