# Does the association differ on an odds ratio scale?

Among the same 9,176 ortholog pairs, the human–mouse association odds ratio was 1.19 times as large for ERVs as for nearby nonrepeat controls under the broad definition. Its paired 95% interval was 0.92–1.54. The localized comparison had only 21 ERV and 11 control joint positives and substantially wider uncertainty. Both intervals include one. These data do not establish greater ERV concordance.

| Endpoint | Joint positives, ERV / control | Adjusted OR, ERV / control | Log OR difference L | Ratio and paired 95% interval | Component bootstrap interval for ratio |
|---|---:|---:|---:|---:|---:|
| Broad | 239 / 226 | 1.693 / 1.418 | 0.177 | 1.194 (0.923–1.544) | 0.934–1.591 |
| Localized | 21 / 11 | 1.656 / 1.248 | 0.283 | 1.327 (0.531–3.316) | 0.542–3.815 |

The ratio changed by a factor of 1.111 (0.438–2.820) on localization. The absolute excess difference D declined from +1.718 to +0.541 per 1,000. The paired change in L is a stability check. Simulations below evaluate each endpoint separately.

## What scale changes

The shared-activation generator treats both position labels equally. In the high versus low activation state, the log probability ratio rises by the same amount per marked label. The observed four-state probabilities within each species and stratum are preserved in expectation. With observed prevalences, the population absolute and relative contrasts have **opposite signs**. This follows from the model's cell probabilities, independently of sampling error. Conditioning on margins does not make the OR ratio a mechanistic estimand.

| Endpoint under shared activation | Population D per 1,000 | Population OR ratio | Bias in L | Coverage of L | Excluded D = 0 | Excluded L = 0 |
|---|---:|---:|---:|---:|---:|---:|
| Broad, equal margins | 0 | 1.000 | −0.0039 | 94.0% | 6.9% | 6.0% |
| Broad, observed margins | +0.577 | 0.971 | +0.0007 | 96.0% | 10.1% | 4.6% |
| Localized, equal margins | 0 | 1.000 | −0.0138 | 94.3% | 6.8% | 5.7% |
| Localized, observed margins | +0.215 | 0.976 | −0.0013 | 95.6% | 6.9% | 4.4% |

The last two columns use a supplementary check with the same cluster sandwich method for both statistics on each simulated dataset. With observed margins, zero is false for both contrasts. The zero-exclusion rates therefore differ from errors against their true targets. For broad marking, D excluded zero 5.5 percentage points more often than L (paired Monte Carlo SE 1.07 points). The original percentile bootstrap for D gave 9.8% zero exclusion in these same datasets. Neither contrast can distinguish an ERV-specific mechanism from all plausible shared backgrounds.

Across eight conditions, 95% intervals for L covered their population targets 93.8–96.0% of the time. For independent species with linked blocks the rejection rates of a true zero were 4.1% broad and 5.8% localized. When an ERV OR of 2 was imposed, concordance within species also transmitted association to controls. The true broad OR ratio was 1.388 and power was 73.5%. The true localized ratio was 1.990 and power was 29.0%. The localized estimate is too imprecise to exclude substantial differences. All fits were finite.

## Methods and checks

The [frozen specification](FREEZE.md) defines L and its population target. Separately for each position type, condition on both species' margins in 124 original strata and fit the common log OR by exponential tilting. For L, subtract control from ERV and propagate both profile-score contributions jointly across 4,941 linked components. Use a normal 95% interval and assess the linear approximation with 2,000 component bootstrap refits sharing draws across arms and endpoints. The bootstrap check had no nonfinite draws. Component independence, adequate within-stratum support and the chosen dependence model limit generalization. A common OR summarizes potential stratum heterogeneity.

Each condition uses 1,000 datasets from the [prior calibration generator](../../calibration/METHODS.md). The target log OR solves the population profile equation with the observed stratum weights. Covariance and OR contrasts are evaluated against their own population targets. One-stratum fits matched SciPy. Numerical derivative, identical-arm cancellation and component perturbation tests passed. The broad replays reproduced 4,000 earlier absolute contrasts. After fitting, a supplementary replay used the centered product of within-stratum residuals as the derivative for D, with the same component correction as L. All 8,000 replays reproduced the absolute estimates.

From the project root run `.venv/Scripts/python.exe -B FreshStudy/revision/estimand/analysis.py`, followed by `.venv/Scripts/python.exe -B FreshStudy/revision/estimand/scale_check.py`. Add `--test` to the first command for fixture checks alone.

The [observed fits](observed.tsv) and [bootstrap refits](bootstrap.tsv) store log-scale estimates. [Calibration](calibration.tsv), [population cells](population_cells.tsv) and [replicate results](replicates.tsv) document targets and errors. [Paired method comparison](sandwich_comparison.tsv) uses the same interval method on both scales. [Earlier bootstrap comparison](broad_scale_decisions.tsv) retains the original absolute interval method. [Run metadata](run.json) and [replay checks](scale_check.json) record seeds, versions and hashes.
