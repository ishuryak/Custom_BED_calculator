#!/usr/bin/env python3
"""Trial influence on the mucositis fit, read from the saved refits with one trial removed.

Usage: python3 influence_acute.py APP_DIR OUT_DIR
  APP_DIR  checkout of the calculator repository. The posterior arrays of the validation step
           (docs/development/2026_11_10_early_toxicity/step6_review/cache/*.npz) are not committed
           and must be present locally (regenerate with tools/early_tox/step6_validate.py).
Writes influence_acute.csv: one row for the full fit and one per omitted trial (22), with posterior
medians of the parameters and the odds ratio of severe mucositis for 55 Gy / 20 fractions against
70 Gy / 35 fractions (radiation schedules alone, with 95% interval) and against 66 Gy / 33 fractions
at 6 per week (alone, and with one step less of the chemotherapy term).
No model is fitted here. Every archive is checked against its recorded hash, identity and gate.
"""
import hashlib, json, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import feasibility as fz  # noqa: E402

STEP6 = os.path.join("docs", "development", "2026_11_10_early_toxicity", "step6_review")
PARS = ("ab", "r", "kappa", "gamma")


def read(base, man, gates, key, held):
    path = os.path.join(base, "cache", key + ".npz")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} is missing: the saved refits are not committed, see the usage text")
    if hashlib.sha256(open(path, "rb").read()).hexdigest() != man[key]["sha256"]:
        raise ValueError(f"{key}: file hash differs from the manifest")
    g = gates[(gates.model == "candidate") & (gates.held_out == held)]
    with np.load(path, allow_pickle=False) as z:
        if len(g) != 1 or not bool(g.gate_pass.item()) or not (g.identity.item() == man[key]["identity"] == z["identity"].item()):
            raise ValueError(f"{key}: fit gate or identity does not match")
        out = {k: z[k] for k in ("families",) + PARS}
    for k in PARS:
        if out[k].shape != (4000,) or not np.isfinite(out[k]).all():
            raise ValueError(f"{key}: {k} is not 4,000 finite draws")
    return out


def main(app, out_dir):
    base = os.path.join(app, STEP6)
    man = json.load(open(os.path.join(base, "cache", "cache_manifest.json")))
    gates = pd.read_csv(os.path.join(base, "fit_gates.csv"))
    full = read(base, man, gates, "candidate__all_primary", "none (all primary)")
    families = list(full["families"])
    if len(set(families)) != 22 or len(families) != 22:
        raise ValueError("expected 22 distinct trial families in the full fit")
    rows = []
    for j in ["none"] + families:
        z = full if j == "none" else read(base, man, gates, "candidate__without_" + j, j)
        if list(z["families"]) != [x for x in families if x != j]:
            raise ValueError(f"{j}: the fitted families are not the complement of the omitted trial")
        E = lambda D, m, k: fz.early_fit_E(D, m, fz.treatment_days(m, k), z["ab"], z["r"])  # noqa: E731
        lor70, lor66 = z["kappa"] * (E(55, 20, 5) - E(70, 35, 5)), z["kappa"] * (E(55, 20, 5) - E(66, 33, 6))
        or70 = np.percentile(np.exp(lor70), [50, 2.5, 97.5])
        rows.append(dict(omitted=j, **{k: float(np.median(z[k])) for k in PARS},
                         or_vs_70_35=or70[0], or_vs_70_35_lo=or70[1], or_vs_70_35_hi=or70[2],
                         or_vs_66_33=float(np.median(np.exp(lor66))),
                         or_vs_66_33_chemo=float(np.median(np.exp(lor66 - z["gamma"])))))
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "influence_acute.csv")
    pd.DataFrame(rows).to_csv(path, index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print("written", path)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
