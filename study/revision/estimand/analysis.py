"""Reproduce the exploratory paired conditional odds ratio scale analysis.

Run with the study Python and -B from any working directory. Inputs remain
read-only. See FREEZE.md for the prospective specification for this extension.
"""
import os
import sys
sys.dont_write_bytecode = True
for lib in ["OPENBLAS", "MKL", "BLIS", "OMP", "VECLIB", "NUMEXPR"]:
    os.environ[lib + "_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

from pathlib import Path
import importlib.util
import hashlib
import json
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.special import gammaln
from scipy.optimize import brentq
from scipy.stats.contingency import odds_ratio

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
AUDIT = ROOT / "audit"
BOOT_SEED, B, RUNS = 2026121702, 2000, 1000
Z = 1.959963984540054
ARMS = ["h_e", "m_e", "h_c", "m_c"]
FROZEN = "e73529cb9d9b9972b22053f6ce18b9d01b2f757e7c55fcc7833e5fccc9c17fff"
SCENARIOS = ["independent_blocks", "shared_equal", "shared_unequal", "OR2_blocks"]


def module(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


cal = module(ROOT / "calibration" / "calibrate.py")
validation = module(ROOT / "validation.py")
validation.BASE = AUDIT / "analysis"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(name, rows):
    pd.DataFrame(rows).to_csv(OUT / (name + ".tsv"), sep="\t", index=False,
                              na_rep="NA", float_format="%.12g")


def profile(a, b, beta):
    """Solve the 2x2 probability equation and differentiate implicitly."""
    theta = np.exp(beta)
    c = 1 + (theta - 1)*(a+b)
    disc = np.maximum(0., c*c - 4*theta*(theta-1)*a*b)
    root = np.sqrt(disc)
    # Quadratic root in cancellation-safe forms on either side of c = 0.
    q = 2*theta*a*b / np.where(c >= 0, c+root, 1.)
    if theta < 1:
        q = np.where(c < 0, (c-root)/(2*(theta-1)), q)
    q = np.clip(q, np.maximum(0., a+b-1), np.minimum(a, b))
    den = 1 + (theta-1)*(a+b-2*q)
    qa = (q + theta*(b-q))/den
    qb = (q + theta*(a-q))/den
    qbeta = theta*(a-q)*(b-q)/den
    return q, qa, qb, qbeta


def population(n, a, b, t):
    """Profile target for a heterogeneous population mixture."""
    def score(beta):
        return n @ (t - profile(a, b, beta)[0])
    return brentq(score, -16, 16, xtol=1e-12)


def conditional(n, h, m, k, lf):
    """Conditional log-OR from the tilted product of stratum polynomials."""
    lo, p = cal.distribution(n, h, m, lf)
    if len(p) == 1:
        return np.nan
    if k <= lo or k >= lo+len(p)-1:
        return -np.inf if k <= lo else np.inf
    delta = np.arange(len(p)) + lo - k
    lp = np.log(p, out=np.full_like(p, -np.inf), where=p > 0)
    def score(beta):
        values = lp + delta*beta
        return delta @ np.exp(values-values.max())
    return brentq(score, -32., 32.)


def influence(d, H, M, a, b, beta):
    """Profile score linearization. Keep covariance across arms and readouts."""
    if not np.isfinite(beta):
        return np.full(d.G, np.nan)
    q, qa, qb, qbeta = profile(a, b, beta)
    v = H*M - q[d.s] - qa[d.s]*(H-a[d.s]) - qb[d.s]*(M-b[d.s])
    u = np.bincount(d.g, v)/np.dot(d.n, qbeta)
    return u-u.mean()


def se(u):
    return float(np.sqrt(len(u)/(len(u)-1) * (u @ u)))


def evaluate(d, x, weights=None):
    """One conditional fit per arm and the absolute-scale reference."""
    n = d.n if weights is None else np.bincount(d.s, weights).astype(int)
    betas, scores, absolute = [], [], []
    for H, M in [x[:2], x[2:]]:
        if weights is None:
            h, m = np.bincount(d.s, H).astype(int), np.bincount(d.s, M).astype(int)
            k = int(H @ M)
        else:
            h = np.bincount(d.s, H*weights).astype(int)
            m = np.bincount(d.s, M*weights).astype(int)
            k = int((H*M) @ weights)
        if n.max() >= len(d.lf):
            d.lf = gammaln(np.arange(n.max()+1)+1.)
        beta = conditional(n, h, m, k, d.lf)
        betas.append(beta)
        if weights is None:
            absolute.append(1000*(k - np.sum(h*m/n))/d.N)
            scores.append(influence(d, H, M, h/n, m/n, beta))
    if weights is not None:
        return np.asarray(betas)
    return np.asarray(betas), np.asarray(scores), np.asarray(absolute)


def fixture_tests():
    n, h, m, k = 20, 7, 9, 5
    lf = gammaln(np.arange(n+1)+1.)
    est = conditional(np.array([n]), np.array([h]), np.array([m]), k, lf)
    scipy_fit = odds_ratio([[k, h-k], [m-k, n-h-m+k]], kind="conditional")
    np.testing.assert_allclose(np.exp(est), scipy_fit.statistic, rtol=1e-9)
    a, b = np.array([.08, .3, .79]), np.array([.2, .4, .94])
    for beta in [-1.5, 0., 1.5]:
        q, qa, qb, qbeta = profile(a, b, beta)
        np.testing.assert_allclose(q*(1-a-b+q), np.exp(beta)*(a-q)*(b-q), atol=1e-12)
        np.testing.assert_allclose(population(np.array([21,31,9]), a, b, q), beta, atol=1e-8)
        for i, deriv in enumerate([qa, qb, qbeta]):
            pars = [a, b, beta]
            pars[i] = pars[i] + 1e-6
            plus = profile(*pars)[0]
            pars[i] = pars[i] - 2e-6
            minus = profile(*pars)[0]
            np.testing.assert_allclose((plus-minus)/2e-6, deriv, atol=1e-8)
    f = pd.DataFrame(dict(stratum=["A"]*n, hchr="h", mchr="m",
                          htss=np.arange(n)*110000, mtss=np.arange(n)*110000))
    f.loc[1, "htss"] = 70000
    d = cal.Design(f, validation)
    H = (np.arange(n) < h).astype(int)
    M = ((np.arange(n) >= h-k) & (np.arange(n) < h-k+m)).astype(int)
    x = np.array([H, M, H, M])
    fit, u, absolute = evaluate(d, x)
    assert fit[0] == fit[1] and absolute[0] == absolute[1] and se(u[0]-u[1]) == 0.
    np.testing.assert_allclose(fit, evaluate(d, x, np.ones(n, int)), atol=1e-11)
    # Check the cluster influence numerically at the population root.
    def weighted_root(weights):
        return population(np.array([weights.sum()]), np.array([weights @ H/weights.sum()]),
                          np.array([weights @ M/weights.sum()]), np.array([weights @ (H*M)/weights.sum()]))
    beta = weighted_root(np.ones(n))
    u = influence(d,H,M,np.array([H.mean()]),np.array([M.mean()]),beta)
    perturb = 1e-5*(d.g == d.g[0])
    fd = (weighted_root(1+perturb)-weighted_root(1-perturb))/2e-5
    np.testing.assert_allclose(u[d.g[0]], fd, atol=1e-8)


def load():
    broad = validation.make_matches(validation.get_table("opportunities"))
    local = pd.read_csv(AUDIT / "localized.tsv", sep="\t", dtype={"stratum": str})
    for key in ["h", "m", "stratum"]:
        assert broad[key].equals(local[key])
    assert (local[ARMS].to_numpy() <= broad[ARMS].to_numpy()).all()
    d = cal.Design(broad, validation)
    d.lf = gammaln(np.arange(d.N*2+1)+1.)
    return d, {"broad": broad, "localized": local}


def observed(d, endpoints):
    fits, values, rows = [], [], []
    for endpoint, frame in endpoints.items():
        x = frame[ARMS].to_numpy(dtype=int).T
        values.append(x)
        fits.append(evaluate(d, x))
    boot = np.empty((B, 2, 2))
    rand = np.random.default_rng(BOOT_SEED)
    for b in range(B):
        weights = np.bincount(rand.integers(d.G, size=d.G), minlength=d.G)[d.g]
        for j, x in enumerate(values):
            boot[b, j] = evaluate(d, x, weights)
    write("bootstrap", dict(draw=np.arange(B)+1, broad_erv=boot[:, 0, 0],
                            broad_control=boot[:, 0, 1], localized_erv=boot[:, 1, 0],
                            localized_control=boot[:, 1, 1]))
    def record(endpoint, contrast, est, u, samples, absolute, counts=None):
        finite = samples[np.isfinite(samples)]
        lower, upper = np.quantile(finite, [.025,.975])
        err = se(u)
        row = dict(endpoint=endpoint, contrast=contrast, log_estimate=est,
                   sandwich_se=err, lower=est-Z*err, upper=est+Z*err,
                   ratio=np.exp(est), ratio_lower=np.exp(est-Z*err), ratio_upper=np.exp(est+Z*err),
                   bootstrap_low=lower, bootstrap_high=upper, bootstrap_sd=finite.std(ddof=1),
                   bootstrap_finite=len(finite), absolute_per_1000=absolute)
        if counts is not None:
            row.update(human=counts[0].sum(), mouse=counts[1].sum(), both=counts[0] @ counts[1])
        rows.append(row)
    for j, (est, u, absolute) in enumerate(fits):
        endpoint = list(endpoints)[j]
        for i, arm in enumerate(["ERV","control"]):
            record(endpoint, arm, est[i], u[i], boot[:, j, i], absolute[i], values[j][2*i:2*i+2])
        record(endpoint, "ERV_minus_control", est[0]-est[1], u[0]-u[1],
               boot[:,j,0]-boot[:,j,1], absolute[0]-absolute[1])
    change = [b-a for a,b in zip(fits[0],fits[1])]
    bootchange = boot[:,1]-boot[:,0]
    record("localized_minus_broad", "ERV_minus_control", change[0][0]-change[0][1],
           change[1][0]-change[1][1], bootchange[:,0]-bootchange[:,1], change[2][0]-change[2][1])
    write("observed", rows)
    print(pd.DataFrame(rows)[["endpoint", "contrast", "log_estimate", "sandwich_se", "ratio"]], flush=True)


def simulation(d, endpoints):
    results, details, cells = [], [], []
    for stream, (endpoint, frame) in zip([2,4], endpoints.items()):
        original = [cal.frequencies(frame, d, sp) for sp in "hm"]
        for sid, spec in enumerate(cal.PAIRED):
            scenario = spec[0]
            if scenario not in SCENARIOS:
                continue
            params, D, _, pop = cal.paired_target(d, original, spec)
            ph, pm = params[:2]
            prob = np.array([[r["p_EE"],r["p_CC"]] for r in pop])
            a, b = ph @ cal.STATE, pm @ cal.STATE
            beta = [population(d.n,a[:,j],b[:,j],prob[:,j]) for j in range(2)]
            L = beta[0] - beta[1]
            if abs(L) < 1e-10:
                L = 0.
            if scenario in ("independent_blocks", "shared_equal"):
                assert L == 0. and D == 0.
            if scenario == "OR2_blocks":
                np.testing.assert_allclose(beta[0], np.log(2.), atol=1e-9)
            for j, r in enumerate(pop):
                r.update(endpoint=endpoint, q_EE=profile(a[j,0], b[j,0], beta[0])[0],
                         q_CC=profile(a[j,1], b[j,1], beta[1])[0])
                cells.append(r)
            for i in range(RUNS):
                x = cal.generate(cal.rng(stream,sid,i), d, params)
                est, u, absolute = evaluate(d, x)
                delta, err = est[0]-est[1], se(u[0]-u[1])
                details.append(dict(endpoint=endpoint, scenario=scenario, replicate=i+1,
                                    D=D, L=L, estimate_D=absolute[0]-absolute[1],
                                    estimate_L=delta, log_ERV=est[0], log_control=est[1],
                                    se=err, low=delta-Z*err, high=delta+Z*err))
            y = pd.DataFrame(details[-RUNS:])
            finite = np.isfinite(y.low) & np.isfinite(y.high)
            y = y.loc[finite]
            covered = (y.low <= L) & (y.high >= L)
            reject = (y.low > 0.) | (y.high < 0.)
            def mcse(rate):
                return np.sqrt(rate*(1-rate)/len(y))
            ok = (finite.all() and covered.mean() >= .90 and
                  (L != 0. or reject.mean() <= .075))
            row = dict(endpoint=endpoint, scenario=scenario, n=RUNS, finite=len(y),
                       target_D=D, mean_D=y.estimate_D.mean(), bias_D=y.estimate_D.mean()-D,
                       target_ERV_OR=np.exp(beta[0]), target_control_OR=np.exp(beta[1]),
                       target_L=L, target_ratio=np.exp(L), mean_L=y.estimate_L.mean(),
                       bias_L=y.estimate_L.mean()-L, sd_L=y.estimate_L.std(), mean_se=y.se.mean(),
                       coverage_L=covered.mean(), reject_target=1.-covered.mean(),
                       coverage_mcse=mcse(covered.mean()), reject_zero=reject.mean(),
                       reject_zero_mcse=mcse(reject.mean()), zero_true=int(L == 0.),
                       status="within_limits" if ok else "unreliable")
            results.append(row)
            print(endpoint, scenario, "L", L, "coverage", row["coverage_L"], "reject_zero", row["reject_zero"], flush=True)
    write("population_cells", cells)
    write("replicates", details)
    write("calibration", results)
    # Broad simulations reuse the exact existing streams for scale comparison.
    ext = pd.read_csv(ROOT / "calibration" / "specificity_replicates.tsv", sep="\t")
    linked = pd.DataFrame(details)
    linked = linked.loc[linked.endpoint == "broad"].merge(ext, on=["scenario","replicate"], validate="one_to_one")
    assert len(linked) == RUNS*len(SCENARIOS)
    np.testing.assert_allclose(linked.estimate_D, linked.estimate, atol=1e-9)
    np.testing.assert_allclose(linked.D, linked.target, atol=1e-9)
    linked["excludes_D0"] = (linked.low_2000 > 0.) | (linked.high_2000 < 0.)
    linked["excludes_L0"] = (linked.low > 0.) | (linked.high < 0.)
    write("broad_scale_decisions", linked.groupby(["scenario","excludes_D0","excludes_L0"]).size().reset_index(name="datasets"))


def main():
    files = [OUT / "FREEZE.md", Path(__file__).resolve(), ROOT / "validation.py",
             ROOT / "calibration" / "calibrate.py", ROOT / "calibration" / "specificity_replicates.tsv",
             AUDIT / "localized.tsv"] + [validation.BASE / f"{stem}.tsv" for stem in ["opportunities","h_matches","m_matches"]]
    assert digest(files[0]) == FROZEN
    fixture_tests()
    print("Fixture tests passed", flush=True)
    if sys.argv[1:] == ["--test"]:
        return
    assert len(sys.argv) == 1
    d, endpoints = load()
    observed(d, endpoints)
    simulation(d, endpoints)
    meta = dict(bootstrap_seed=BOOT_SEED, bootstrap_draws=B, dataset_seed=cal.SEED,
                simulation_streams={"broad":2, "localized":4}, datasets_per_scenario=RUNS,
                scenarios=SCENARIOS, fixtures="passed", broad_pair_reconstruction="passed",
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                pandas=pd.__version__, design=d.report(),
                sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files})
    (OUT / "run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
