"""Reproduce the two Monte Carlo calibrations with local audited inputs.

Run with the project's Python and -B from any working directory.
The generator is conditional on the observed study design. No network use.
"""
import os
import sys

sys.dont_write_bytecode = True
for lib in ["OPENBLAS", "MKL", "BLIS", "OMP", "VECLIB", "NUMEXPR"]:
    os.environ[lib + "_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

from pathlib import Path
from hashlib import sha256
import itertools
import json
import platform
import importlib.util
import time
import numpy as np
import pandas as pd
import scipy
from scipy.special import gammaln
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom
from scipy.stats.contingency import odds_ratio

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
AUDIT = ROOT / "audit"
SOURCE = AUDIT / "analysis"
SEED = 2026121701
OUTER, PER_BANK = 1000, 20
INNER, LARGE, CHECK = 2000, 10000, 100
RHO, BETA, COPY_PROB = 0.80, 0.90, 0.50


def rng(*stream):
    return np.random.default_rng(np.random.SeedSequence([SEED, *stream]))


def write_table(stem, records):
    pd.DataFrame(records).to_csv(OUT / (stem + ".tsv"), index=False,
                                 sep="\t", na_rep="NA", float_format="%.12g")


class Design:
    def __init__(self, df, validation):
        self.strata, self.s = np.unique(df.stratum, return_inverse=True)
        self.s = self.s.ravel()
        self.n = np.bincount(self.s)
        self.g = validation.clusters(df).ravel()
        self.G = int(max(self.g)) + 1
        self.N = len(df)
        self.S = len(self.n)
        self.lf = gammaln(1.0 + np.arange(max(self.n) + 1))

    def report(self):
        size = np.bincount(self.g)
        return dict(n=self.N, strata=self.S, components=self.G,
                    largest=int(max(size)), sum_squared_share=float(((size/self.N)**2).sum()),
                    linked_fraction=float(size[size > 1].sum() / self.N))


def joint(a, b, odds):
    """Joint success probability at fixed Bernoulli margins and OR >= 1."""
    assert odds >= 1
    c = 1 + (odds - 1) * (a + b)
    return 2 * odds * a * b / (c + np.sqrt(c*c - 4*odds*(odds-1)*a*b))


def uniforms(r, d, blocked):
    # Mixture of gene-specific and component-specific ranks. Identical event
    # probabilities give an intraclass correlation of COPY_PROB squared.
    u = r.random(d.N)
    if blocked:
        u = np.where(r.random(d.N) < COPY_PROB, r.random(d.G)[d.g], u)
    return u


def binary_pair(r, d, a, b, ab, blocked):
    h = uniforms(r, d, blocked) < a[d.s]
    conditional = np.stack([(b - ab) / np.where(a < 1, 1-a, 1),
                            ab / np.where(a > 0, a, 1)])
    m = uniforms(r, d, blocked) < conditional[h.astype(int), d.s]
    return h, m


def signs(r, d, rho):
    h = np.where(r.random(d.G) < 0.5, 1, -1)
    m = np.where(r.random(d.G) < (1 + rho)/2, h, -h)
    return h[d.g], m[d.g]


def distribution(n, h, m, lf):
    """Central conditional law of the sum of overlaps, with support offset."""
    lo = np.maximum(0, h + m - n)
    hi = np.minimum(h, m)
    ids = np.flatnonzero(hi > lo)
    p = np.ones(1)
    for j in ids:
        k = np.arange(lo[j], hi[j] + 1)
        lp = -(lf[k] + lf[h[j]-k] + lf[m[j]-k] + lf[n[j]-h[j]-m[j]+k])
        a = np.exp(lp - lp.max())
        p = np.convolve(p, a/a.sum())
    return int(lo.sum()), p/p.sum()


def tilt(p, x, log_odds):
    z = np.log(p, out=np.full_like(p, -np.inf), where=p > 0) + x * log_odds
    q = np.exp(z-z.max())
    return q/q.sum()


def exact_score(lo, p, k, target):
    """Evaluate the inclusive test and invert its tails at the known target.

    Target inclusion is equivalent to both of its inclusive tails >= .025.
    This avoids root-finding for interval endpoints in every replicate.
    """
    i = k - lo
    assert 0 <= i < len(p)
    if len(p) == 1:
        return np.nan, np.nan, np.nan
    x = np.arange(len(p)) - i
    def tail(q):
        return min(1., 2 * min(q[:i+1].sum(), q[i:].sum()))
    null_p = tail(p)
    target_p = null_p if target == 1 else tail(tilt(p, x, np.log(target)))
    if i == 0:
        return 0., null_p, target_p
    if i + 1 == len(p):
        return np.inf, null_p, target_p
    # Work in log-space with a moving maximum to prevent overflow at large OR.
    logp = np.log(p, out=np.full_like(p, -np.inf), where=p > 0)
    def eq(t):
        z = logp + t*x
        return np.dot(x, np.exp(z-z.max()))
    return np.exp(brentq(eq, -40, 40)), null_p, target_p


def conditional_design(lo, p):
    x = np.arange(len(p))
    tails = 2*np.minimum(np.cumsum(p), np.cumsum(p[::-1])[::-1])
    reject = tails < .05
    def power(t):
        return tilt(p, x, t)[reject].sum()
    if reject[-1]:
        r = 1.
        while power(r) < .80:
            r *= 1.5
        mde = float(np.exp(brentq(lambda t: power(t) - .8, 0., r)))
    else:
        mde = None
    return dict(support=[lo, lo+len(p)-1], marginal_size=float(power(0)),
                power_or2=float(power(np.log(2))), mde_or_80=mde)


def summarize(method, name, target, estimates, coverage, reject, is_null, banks=1):
    """Report true-target errors separately from tests of OR=1 or D=0."""
    def rate(x):
        return float(np.mean(x))
    def se(x):
        if banks > 1:
            return x.reshape(banks, -1).mean(axis=1).std(ddof=1)/np.sqrt(banks)
        return x.std(ddof=1)/np.sqrt(len(x))
    good = np.isfinite(estimates)
    coverage = np.asarray(coverage, float)
    reject = np.asarray(reject, float)
    return dict(procedure=method, scenario=name, n_sim=len(estimates), target=target,
                mean_estimate=rate(estimates[good]), bias=rate(estimates[good])-target,
                finite_estimates=int(good.sum()), coverage_95=rate(coverage),
                coverage_mcse=se(coverage), reject_target=1-rate(coverage),
                reject_reference=rate(reject), reject_reference_mcse=se(reject),
                reference_is_true=int(is_null), false_positive_rate=rate(reject) if is_null else np.nan,
                power=rate(reject) if not is_null else np.nan,
                calibration="unreliable" if (1-rate(coverage) > .075 + 1e-12 or rate(coverage) < .90)
                            else "within_limits")


REGIONAL = [
    # name, data-generating process, population conditional odds ratio
    ("fixed_null", "fixed", 1.),
    ("fixed_OR2", "fixed", 2.),
    ("independent", "iid", 1.),
    ("independent_blocks", "blocks", 1.),
    ("equal_species_blocks", "blocks", 1.),
    ("shared_blocks", "shared", 1.5),
    ("OR2_blocks", "blocks", 2.),
]


def regional(x, d):
    h0 = np.bincount(d.s, x.hpos).astype(int)
    m0 = np.bincount(d.s, x.mpos).astype(int)
    base, law = distribution(d.n, h0, m0, d.lf)
    design = conditional_design(base, law)
    design.update(d.report())
    design["observed_h"], design["observed_m"] = int(h0.sum()), int(m0.sum())
    summary, runs, cells = [], [], []
    for sid, (name, process, odds) in enumerate(REGIONAL):
        r = rng(1, sid)
        a, b = h0/d.n, m0/d.n
        if name == "equal_species_blocks":
            a = b = (a+b)/2
        p11 = joint(a, b, odds)
        dh, dm = np.zeros_like(a), np.zeros_like(b)
        if process == "fixed":
            # Simulate the sufficient statistic directly, with exactly fixed
            # margins, using a product of the tilted stratum distributions.
            draws = np.zeros(OUTER, dtype=int)
            for j, (n, h, m) in enumerate(zip(d.n, h0, m0)):
                k = np.arange(max(0, h+m-n), min(h, m)+1)
                q = tilt(hypergeom.pmf(k, n, h, m), k, np.log(odds))
                draws += r.choice(k, OUTER, p=q)
                p11[j] = k @ q / n
        if process == "shared":
            # Correlated fair signs are attached to the linked components.
            # Choose stratum-specific loadings to impose exactly OR 1.5.
            u, v = np.minimum(a, 1-a), np.minimum(b, 1-b)
            ratio = np.sqrt(np.maximum(0, p11-a*b) / np.where(u*v > 0, RHO*u*v, 1))
            assert max(ratio) <= 1 + 1e-10
            dh, dm = ratio*u, ratio*v
            np.testing.assert_allclose(a*b + RHO*dh*dm, p11, atol=1e-12)
        for j in range(d.S):
            cells.append(dict(scenario=name, stratum=d.strata[j], n=d.n[j],
                              human=a[j], mouse=b[j], both=p11[j], h_loading=dh[j],
                              m_loading=dm[j], target_OR=odds))
        for i in range(OUTER):
            if process == "fixed":
                k, h, m = draws[i], h0, m0
                lo, p = base, law
            else:
                if process == "shared":
                    zh, zm = signs(r, d, RHO)
                    H = r.random(d.N) < a[d.s] + zh*dh[d.s]
                    M = r.random(d.N) < b[d.s] + zm*dm[d.s]
                else:
                    H, M = binary_pair(r, d, a, b, p11, process == "blocks")
                h = np.bincount(d.s, H).astype(int)
                m = np.bincount(d.s, M).astype(int)
                k = int((H & M).sum())
                lo, p = distribution(d.n, h, m, d.lf)
            est, p1, pt = exact_score(lo, p, k, odds)
            runs.append(dict(scenario=name, replicate=i+1, target_OR=odds,
                             human=h.sum(), mouse=m.sum(), both=k, OR=est,
                             p_reference=p1, p_target=pt, expected=(h*m/d.n).sum()))
        sub = pd.DataFrame(runs[-OUTER:])
        if sub.p_reference.isna().any():
            raise RuntimeError("Unidentified conditional test, inspect simulated margins")
        val = summarize("conditional_OR", name, odds, sub.OR.to_numpy(),
                        sub.p_target >= .05, sub.p_reference < .05, odds == 1.)
        summary.append(val)
        print("regional", name, "coverage", val["coverage_95"], "reject", val["reject_reference"], flush=True)
    write_table("regional_replicates", runs)
    write_table("regional_cells", cells)
    write_table("regional_summary", summary)
    return design, summary


# Within species the four states are 00, 01, 10, 11 (ERV first).
STATE = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])


def frequencies(frame, d, sp):
    code = 2*frame[sp+"_e"].to_numpy(int) + frame[sp+"_c"].to_numpy(int)
    table = np.bincount(4*d.s + code, minlength=4*d.S).reshape(d.S, 4)
    return table/d.n[:, None]


def shifted_states(p, beta):
    """Conditional state probabilities given the two regional sign levels.

    The conditional log likelihood ratio of states for high vs low activation
    increases by exactly 2*beta per mark, regardless of site label.
    """
    count = STATE.sum(axis=1)
    intercept = np.array([brentq(lambda a: row @ np.tanh(a + beta*count),
                                 -2*beta-1, 1) for row in p])
    diff = np.tanh(intercept[:, None] + beta*count) * p
    conditional = np.stack([p-diff, p+diff])
    np.testing.assert_allclose(conditional.sum(axis=-1), 1., atol=1e-10)
    np.testing.assert_allclose(conditional.mean(axis=0), p, atol=1e-12)
    assert conditional.min() >= -1e-12
    return conditional, diff @ STATE


def state_draw(r, d, conditional, z):
    thresholds = np.cumsum(conditional, axis=2)[:, :, :3]
    return (r.random((d.N, 1)) >= thresholds[(z > 0).astype(int), d.s]).sum(axis=1)


def generate(r, d, params):
    ph, pm, qh, qm, rho, odds, blocked = params
    if odds > 1:
        # Generate the ERV pair first. Draw each control from its exact
        # conditional distribution given the same-species ERV state.
        a, b = ph[:, 2:].sum(axis=1), pm[:, 2:].sum(axis=1)
        h, m = binary_pair(r, d, a, b, joint(a, b, odds), blocked)
        def control(p, e):
            by_e = p.reshape(d.S, 2, 2)
            den = by_e.sum(axis=2)
            cut = by_e[:, :, 1]/np.where(den > 0, den, 1)
            return uniforms(r, d, blocked) < cut[d.s, e.astype(int)]
        return np.array([h, m, control(ph, h), control(pm, m)], dtype=int)
    if blocked:
        zh, zm = signs(r, d, rho)
        h = state_draw(r, d, qh, zh)
        m = state_draw(r, d, qm, zm)
    else:
        h = state_draw(r, d, np.stack([ph, ph]), np.ones(d.N))
        m = state_draw(r, d, np.stack([pm, pm]), np.ones(d.N))
    return np.array([h//2, m//2, h%2, m%2])


PAIRED = [
    # Name, symmetrize ERV/control, rho, ERV OR, local dependence
    ("independent", False, 0., 1., False),
    ("independent_blocks", False, 0., 1., True),
    ("shared_equal", True, RHO, 1., True),
    ("shared_unequal", False, RHO, 1., True),
    ("OR2_independent_genes", False, 0., 2., False),
    ("OR2_blocks", False, 0., 2., True),
]


def paired_target(d, original, spec):
    name, equal, rho, odds, blocked = spec
    ph, pm = [v.copy() for v in original]
    if equal:
        for p in (ph, pm):
            p[:, 1:3] = p[:, 1:3].mean(axis=1, keepdims=True)
    qh, dh = shifted_states(ph, BETA)
    qm, dm = shifted_states(pm, BETA)
    if odds > 1 or not blocked:
        dh[:] = dm[:] = 0
    mu_h, mu_m = ph @ STATE, pm @ STATE
    cov = rho * dh * dm
    if odds > 1:
        a, b = mu_h[:, 0], mu_m[:, 0]
        cov[:, 0] = joint(a, b, odds) - a*b
        def slope(p):
            # E(C|E=1) - E(C|E=0). Constant E means zero contribution.
            e, c = (p @ STATE).T
            return (p[:, 3] - e*c)/np.where(e*(1-e) > 0, e*(1-e), 1)
        cov[:, 1] = cov[:, 0] * slope(ph) * slope(pm)
    terms = (d.n @ cov)*1000/d.N
    target = float(terms[0] - terms[1])
    if equal or (odds == 1 and rho == 0):
        assert abs(target) < 1e-10
        target = 0.
    rows = []
    for j in range(d.S):
        row = dict(scenario=name, stratum=d.strata[j], n=d.n[j], sign_correlation=rho)
        for sp, p, load in [("h", ph, dh), ("m", pm, dm)]:
            for k, label in enumerate(["neither", "control", "ERV", "both"]):
                row[sp+"_"+label] = p[j, k]
            row[sp+"_dE"], row[sp+"_dC"] = load[j]
        row["p_EE"], row["p_CC"] = (mu_h[j]*mu_m[j] + cov[j])
        row["cov_EE"], row["cov_CC"] = cov[j]
        rows.append(row)
    return (ph, pm, qh, qm, rho, odds, blocked), target, terms, rows


def sparse_counts(d, x):
    """Component counts for four stratum margins and one signed overlap."""
    i, j = np.nonzero(x)
    k = x[0]*x[1] - x[2]*x[3]
    keep = k != 0
    rows = np.r_[i*d.S + d.s[j], np.full(keep.sum(), 4*d.S)]
    cols = np.r_[d.g[j], d.g[keep]]
    vals = np.r_[np.ones(len(i), dtype=np.float32), k[keep].astype(np.float32)]
    return csr_matrix((vals, (rows, cols)), shape=(4*d.S+1, d.G))


def cluster_bank(d, r, count):
    """Multinomial component draws in small batches, unit weights first."""
    w = np.empty((d.G, count + 1), dtype=np.float32)
    w[:, 0] = 1
    for a in range(1, count+1, 64):
        b = min(a+64, count+1)
        ix = r.integers(d.G, size=(b-a, d.G))
        ix += d.G*np.arange(b-a)[:, None]
        w[:, a:b] = np.bincount(ix.ravel(), minlength=ix.size).reshape(b-a, d.G).T
    counts = csr_matrix((np.ones(d.N, dtype=np.float32), (d.s, d.g)),
                        shape=(d.S, d.G))
    den = (counts @ w).astype(float)
    assert den.max() < 2**24
    return w, den, np.maximum(den, 1.), 1000/den.sum(axis=0)


def scores(a, bank):
    """Compute full paired contrast and recompute each draw's margins."""
    w, den, safe, scale = bank
    terms = (a @ w).astype(float)
    h, m, c, t = terms[:-1].reshape(4, *den.shape)
    delta = (terms[-1] - ((h*m-c*t)/safe).sum(axis=0))*scale
    def support(x, y):
        return ((x>0) & (x<den) & (y>0) & (y<den)).any(axis=0)
    return delta, support(h, m) & support(c, t)


def paired(y, d):
    assert OUTER % PER_BANK == CHECK % PER_BANK == LARGE % INNER == 0
    original = [frequencies(y, d, sp) for sp in "hm"]
    all_cells, runs, summary = [], [], []
    scenarios = [paired_target(d, original, spec) for spec in PAIRED]
    for _, _, _, rows in scenarios:
        all_cells.extend(rows)
    write_table("specificity_cells", all_cells)
    # Share a bank across 20 independent simulated datasets. Use independent
    # banks between batches. Monte Carlo errors use the batch means.
    for group in range(OUTER//PER_BANK):
        reps = LARGE if group*PER_BANK < CHECK else INNER
        prepared = []
        for sid, (params, target, terms, _) in enumerate(scenarios):
            for j in range(PER_BANK):
                i = group*PER_BANK + j
                x = generate(rng(2, sid, i), d, params)
                h, m, c, t = x
                record = dict(scenario=PAIRED[sid][0], replicate=i+1, bank=group+1,
                              target=target, target_ERV=terms[0], target_control=terms[1],
                              h_E=h.sum(), m_E=m.sum(), h_C=c.sum(), m_C=t.sum(),
                              h_both=(h*c).sum(), m_both=(m*t).sum(),
                              EE=(h*m).sum(), CC=(c*t).sum())
                prepared.append((sparse_counts(d, x), record, []))
        # Bound memory even on machines where the full 10,000-draw bank
        # would exceed available RAM. Counts remain exact in float32.
        chunk = min(INNER, max(10, int(75_000_000/(d.G + 20*d.S))))
        r = rng(3, group)
        for start in range(0, reps, chunk):
            bank = cluster_bank(d, r, min(chunk, reps-start))
            for a, record, draws in prepared:
                delta, supported = scores(a, bank)
                if not start:
                    record.update(estimate=delta[0], unsupported=0)
                record["unsupported"] += int((~supported[1:]).sum())
                draws.append(delta[1:].copy())
            del bank
        for _, record, draws in prepared:
            samples = np.concatenate(draws)
            for size in [INNER//2, INNER] + ([LARGE] if reps == LARGE else []):
                low, high = np.quantile(samples[:size], [.025, .975])
                record["low_"+str(size)] = low
                record["high_"+str(size)] = high
            record.update(inner_draws=reps, unsupported_fraction=record["unsupported"]/reps)
            runs.append(record)
        if group == 0 or (group+1) % 5 == 0:
            print("paired", (group+1)*PER_BANK, "of", OUTER, "per scenario", flush=True)
    data = pd.DataFrame(runs)
    write_table("specificity_replicates", data)
    for name in [v[0] for v in PAIRED]:
        sub = data.loc[data.scenario == name]
        target = sub.target.iloc[0]
        def intervals(size):
            return sub["low_"+str(size)], sub["high_"+str(size)]
        low, high = intervals(INNER)
        covered = (low <= target) & (high >= target)
        reject = (low > 0) | (high < 0)
        val = summarize("paired_percentile", name, target, sub.estimate.to_numpy(),
                        covered, reject, abs(target) < 1e-10, OUTER//PER_BANK)
        val.update(target_ERV=sub.target_ERV.iloc[0], target_control=sub.target_control.iloc[0],
                   unstable_draw_fraction=sub.unsupported_fraction.mean(),
                   approximate_shift_80=target-low.quantile(.20),
                   inner_draws=INNER, sensitivity_n=CHECK)
        for size in [INNER//2, LARGE]:
            l, u = intervals(size)
            keep = l.notna()
            cov = (l <= target) & (u >= target)
            val["coverage_"+str(size)] = cov[keep].mean()
            val["coverage_base_same_"+str(size)] = covered[keep].mean()
            val["classification_change_"+str(size)] = (cov[keep] != covered[keep]).mean()
        summary.append(val)
        print("specificity", name, "coverage", val["coverage_95"], "reject", val["reject_reference"], flush=True)
    write_table("specificity_summary", summary)
    return d.report(), summary


def test_fixtures(validation):
    for n, h, m in [(8, 4, 6), (7, 0, 3), (6, 2, 1), (12, 4, 5)]:
        lo, p = distribution(np.array([n]), np.array([h]), np.array([m]), gammaln(np.arange(n+1)+1))
        overlaps = [sum(i < h for i in v) for v in itertools.combinations(range(n), m)]
        for odds in [1., 2.]:
            tab = np.bincount(overlaps, weights=odds**np.asarray(overlaps))[lo:]
            np.testing.assert_allclose(tilt(p, np.arange(len(p)), np.log(odds)), tab/tab.sum(), atol=1e-12)
        if len(p) > 2:
            k = lo+1
            est, p1, p2 = exact_score(lo, p, k, 2.)
            ref = odds_ratio([[k, h-k], [m-k, n-h-m+k]], kind="conditional")
            np.testing.assert_allclose(est, ref.statistic, rtol=1e-8)
            ci = ref.confidence_interval()
            assert (p2 >= .05) == (ci.low <= 2 <= ci.high)
    # Confirm the target identities for asymmetric and correlated profiles.
    aa, bb = np.array([.02, .78]), np.array([.19, .65])
    q = joint(aa, bb, 2.)
    np.testing.assert_allclose(q*(1-aa-bb+q), 2*(aa-q)*(bb-q), atol=1e-12)
    f = pd.DataFrame(dict(stratum=["A"]*8 + ["B"]*8, hchr="h", mchr="m",
                          htss=np.arange(16)*140000, mtss=np.arange(16)*210000))
    f.loc[1, "htss"] = 60000
    f.loc[2, "mtss"] = 270000
    d = Design(f, validation)
    assert d.G == 14 and len(set(d.g[:3])) == 1
    x = rng(0).integers(2, size=(4, 16))
    bank = cluster_bank(d, rng(0, 1), 35)
    actual, _ = scores(sparse_counts(d, x), bank)
    expected = [validation.matched_residuals(x, d.s, w[d.g].astype(float))[2] for w in bank[0].T]
    np.testing.assert_allclose(actual, expected, atol=1e-10)
    original = [np.array([[.4,.1,.3,.2],[.6,.24,.1,.06]]),
                np.array([[.3,.1,.2,.4],[.4,.3,.12,.18]])]
    for spec in PAIRED:
        params, target, terms, _ = paired_target(d, original, spec)
        ph, pm, qh, qm, rho, odds, blocked = params
        pairs = np.zeros((2, 4, 4))
        if odds == 1:
            for u, v in itertools.product(range(2), repeat=2):
                weight = (1 + rho*(1 if u == v else -1))/4
                pairs += weight*qh[u, :, :, None]*qm[v, :, None, :]
        else:
            a, b = (ph @ STATE)[:, 0], (pm @ STATE)[:, 0]
            ab = joint(a,b,odds)
            for i, j in itertools.product(range(4), repeat=2):
                tab = [1-a-b+ab, b-ab, a-ab, ab][2*(i//2)+j//2]
                pairs[:, i,j] = tab*ph[:,i]*pm[:,j]/(a if i//2 else 1-a)/(b if j//2 else 1-b)
        np.testing.assert_allclose(pairs.sum(axis=2), ph, atol=1e-11)
        np.testing.assert_allclose(pairs.sum(axis=1), pm, atol=1e-11)
        cov = np.einsum("sij,ik,jk->sk", pairs, STATE, STATE) - (ph @ STATE)*(pm @ STATE)
        np.testing.assert_allclose(terms, 1000*cov.mean(axis=0), atol=1e-9)


def main():
    if not (AUDIT / "validation.json").is_file():
        raise RuntimeError("Run only after fresh validation is complete")
    spec = importlib.util.spec_from_file_location("validation", ROOT / "validation.py")
    validation = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(validation)
    validation.BASE = SOURCE
    test_fixtures(validation)
    print("Fixture checks passed", flush=True)
    if sys.argv[1:] == ["--test"]:
        return
    if sys.argv[1:]:
        raise ValueError("Only --test is supported")
    inputs = [ROOT / "validation.py", Path(__file__).resolve()] + [
        SOURCE / (stem + ".tsv") for stem in ["opportunities", "h_matches", "m_matches"]]
    meta = dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                system=platform.platform(), seed=SEED, replicates=OUTER, inner=INNER,
                per_bank=PER_BANK, sensitivity_draws=LARGE, sensitivity_n=CHECK,
                sign_correlation=RHO, beta=BETA, component_rank_copy_probability=COPY_PROB,
                tests="passed", sha256={str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in inputs})
    x = validation.get_table("opportunities")
    y = validation.make_matches(x.copy())
    start = time.monotonic()
    meta["regional"], reg = regional(x, Design(x, validation))
    (OUT / "run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    print("Regional time", round(time.monotonic()-start, 1), flush=True)
    meta["specificity"], paired_results = paired(y, Design(y, validation))
    meta["seconds"] = round(time.monotonic()-start, 2)
    (OUT / "run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    print("Total seconds", meta["seconds"], flush=True)


if __name__ == "__main__":
    main()
