"""Post-fit check with the same cluster sandwich on both scales.

The original absolute uncertainty uses a percentile bootstrap. This check
separates the impact of switching scale from switching interval estimators.
It preserves the frozen primary analyses and exactly replays their streams.
"""
import sys
sys.dont_write_bytecode = True
from analysis import (OUT, SCENARIOS, RUNS, Z, cal, np, pd, load, se, write,
                      digest, json)


def absolute(d, x):
    a = np.array([np.bincount(d.s, v)/d.n for v in x])
    h, m, c, t = x - a[:, d.s]
    z = 1000*(h*m-c*t)
    u = np.bincount(d.g, z-z.mean())/d.N
    return z.mean(), se(u)


def main():
    d, endpoints = load()
    draws = pd.read_csv(OUT / "replicates.tsv", sep="\t")
    d0 = pd.read_csv(OUT / "observed.tsv", sep="\t").query("contrast == 'ERV_minus_control'")
    results = []
    observed = []
    for stream, (endpoint, frame) in zip([2,4], endpoints.items()):
        x = frame[["h_e","m_e","h_c","m_c"]].to_numpy(dtype=int).T
        val, err = absolute(d, x)
        np.testing.assert_allclose(val, d0.loc[d0.endpoint == endpoint, "absolute_per_1000"].iloc[0], atol=1e-8)
        observed.append(dict(endpoint=endpoint, D=val, sandwich_se=err, low=val-Z*err, high=val+Z*err))
        original = [cal.frequencies(frame, d, sp) for sp in "hm"]
        for sid, spec in enumerate(cal.PAIRED):
            scenario = spec[0]
            if scenario not in SCENARIOS:
                continue
            params, D, _, _ = cal.paired_target(d, original, spec)
            y = draws[(draws.endpoint==endpoint) & (draws.scenario==scenario)].sort_values("replicate")
            fits = np.asarray([absolute(d, cal.generate(cal.rng(stream,sid,i), d, params))
                               for i in range(RUNS)])
            val, err = fits.T
            np.testing.assert_allclose(val, y.estimate_D, atol=1e-8)
            low, high = val-Z*err, val+Z*err
            rd, rl = (low > 0) | (high < 0), ((y.low > 0) | (y.high < 0)).to_numpy()
            delta = rd.astype(float)-rl
            results.append(dict(endpoint=endpoint, scenario=scenario, n=len(y), target_D=D,
                                target_L=y.L.iloc[0], coverage_D=((low <= D)&(high >= D)).mean(),
                                coverage_L=((y.low <= y.L)&(y.high >= y.L)).mean(),
                                exclude_D0=rd.mean(), exclude_L0=rl.mean(), both=int((rd & rl).sum()),
                                D_only=int((rd & ~rl).sum()), L_only=int((rl & ~rd).sum()),
                                neither=int((~rd & ~rl).sum()), difference=delta.mean(),
                                difference_mcse=delta.std(ddof=1)/np.sqrt(len(y))))
    write("sandwich_comparison", results)
    write("absolute_sandwich", observed)
    files = [OUT / f for f in ["scale_check.py","analysis.py","observed.tsv","replicates.tsv"]]
    (OUT / "scale_check.json").write_text(json.dumps(dict(paired_replay="passed",
        sha256={p.name:digest(p) for p in files}), indent=2)+"\n", encoding="utf-8")
    print("Replayed", len(draws), "matched simulations")


if __name__ == "__main__":
    main()
