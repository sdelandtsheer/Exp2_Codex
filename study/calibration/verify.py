"""Verify saved calibration tables without rerunning simulations."""
import os
for lib in ["OPENBLAS", "MKL", "BLIS", "OMP", "NUMEXPR"]:
    os.environ[lib + "_NUM_THREADS"] = "1"

from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def load(stem):
    return pd.read_csv(HERE / (stem + ".tsv"), sep="\t", dtype={"stratum": str})


def validate():
    meta = json.loads((HERE / "run.json").read_text())
    for path, digest in meta["sha256"].items():
        actual = hashlib.sha256((HERE.parent / path.replace("\\", "/")).read_bytes()).hexdigest()
        assert actual == digest, path
    records = []
    for kind in ["regional", "specificity"]:
        summary = load(kind + "_summary")
        pop = load(kind + "_cells")
        draws = load(kind + "_replicates")
        assert set(summary.scenario) == set(pop.scenario) == set(draws.scenario)
        assert len(draws) == meta["replicates"] * len(summary)
        for row in summary.itertuples(index=False):
            s = row.scenario
            x = draws.loc[draws.scenario == s]
            p = pop.loc[pop.scenario == s]
            assert p.stratum.is_unique and p.n.sum() == meta[kind]["n"]
            assert set(x.replicate) == set(range(1, meta["replicates"]+1))
            if kind == "regional":
                values = x.OR
                covers = x.p_target >= .05
                reject = x.p_reference < .05
                means = {"human": p.human, "mouse": p.mouse, "both": p.both}
                if s.startswith("fixed"):
                    assert (x.human == meta[kind]["observed_h"]).all()
                    assert (x.mouse == meta[kind]["observed_m"]).all()
                else:
                    q = p.both
                    np.testing.assert_allclose(q*(1-p.human-p.mouse+q),
                                               row.target*(p.human-q)*(p.mouse-q), atol=1e-10)
            else:
                values = x.estimate
                low, high = x["low_"+str(meta["inner"])], x["high_"+str(meta["inner"])]
                covers = (low <= row.target) & (high >= row.target)
                reject = (low > 0) | (high < 0)
                assert (x.inner_draws == meta["sensitivity_draws"]).sum() == meta["sensitivity_n"]
                assert (low <= high).all()
                means = {"EE": p.p_EE, "CC": p.p_CC}
                for species in "hm":
                    total = sum(p[species+"_"+label] for label in ["ERV", "control", "both", "neither"])
                    np.testing.assert_allclose(total, 1, atol=1e-10)
                    both = p[species+"_both"]
                    means[species+"_both"] = both
                    means[species+"_E"] = p[species+"_ERV"] + both
                    means[species+"_C"] = p[species+"_control"] + both
                ee = means["EE"] - means["h_E"]*means["m_E"]
                cc = means["CC"] - means["h_C"]*means["m_C"]
                if s.startswith("shared"):
                    np.testing.assert_allclose(ee, p.sign_correlation*p.h_dE*p.m_dE, atol=1e-10)
                    np.testing.assert_allclose(cc, p.sign_correlation*p.h_dC*p.m_dC, atol=1e-10)
                target = np.average(ee-cc, weights=p.n)*1000
                np.testing.assert_allclose(target, row.target, atol=1e-8)
            np.testing.assert_allclose([values.mean()-row.target, covers.mean(), reject.mean()],
                                       [row.bias, row.coverage_95, row.reject_reference], atol=1e-9)
            for variable, probability in means.items():
                observed = x[variable].mean()
                expected = p.n @ probability
                mcse = x[variable].std(ddof=1)/np.sqrt(len(x))
                error = observed - expected
                assert abs(error) <= 6*mcse + 1e-7, (kind, s, variable, error, mcse)
                records.append(dict(procedure=kind, scenario=s, count=variable,
                                    population_mean=expected, simulated_mean=observed,
                                    difference=error, mcse=mcse))
    pd.DataFrame(records).to_csv(HERE / "moment_checks.tsv", sep="\t", index=False,
                                 float_format="%.12g")
    print("Verified input hashes, design, targets, summary fields and", len(records), "count moments")


if __name__ == "__main__":
    validate()
