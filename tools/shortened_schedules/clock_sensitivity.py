#!/usr/bin/env python3
"""Sensitivity of the tumor shares to the overall times used in fitting (delivered times of the
main analysis against nominal reconstructed times). The candidate schedules are the same in both.

Usage: python3 clock_sensitivity.py APP_DIR ARCHIVE_DIR OUT_DIR
  APP_DIR      checkout of the calculator repository (identity and summary records)
  ARCHIVE_DIR  folder holding fit/output_refit_2026_10_25c_{main,nominal_clock} with the full
               posterior archives (di_primary/draws_params.csv and the per-sample conditional
               files). These are large, are not committed, and are read only.
Writes clock_sensitivity.csv: for each fixed total dose, the percentage of posterior samples in
which the effective tumor BED is at least that of 70 Gy / 35 fractions / 47 days. Each fixed-onset
parent sample has equal weight, and its dose-dependent children are averaged within the parent.
No model is fitted here.
"""
import hashlib, json, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import feasibility as fz  # noqa: E402

NUM = ["alpha", "ab", "g", "lambda", "Tk", "lambda_dd", "c_over_alpha", "max_rhat", "min_ess_bulk", "min_ess_tail"]
COLS = ["di_draw", "chain", "iter", "gate_pass", "divergent"] + NUM
PARENT = ["alpha", "ab", "g", "lambda", "Tk"]


def keys():
    out = [(46.5, 15, 19), (54.0, 18, 24), (55.0, 20, 26), (60.0, 25, 33), (65.0, 30, 40)]
    for m in (15, 18, 20, 25, 30):
        T = int(fz.treatment_days(m, 5)[-1])
        for edge in (59.0, 61.0):
            out.append((float(min(fz.fowler_limit_dose(m, T, edge), fz.late_isoeffective_dose(m))), m, T))
    return list(dict.fromkeys(out))


def dd_eff(q, D, m, T):
    A, B, G, L, C = (q[c].to_numpy() for c in ("alpha", "ab", "g", "lambda_dd", "c_over_alpha"))
    bed = D * (1 + D / (m * B))
    return bed - (G * T - L * np.expm1(-A * bed / T) * np.logaddexp(0, 3 * T * (1 - C / bed)) / 3) / A


def checked_children(q, row, z, suffix):
    """The conditional samples of one fixed-onset sample, refused before any arithmetic unless every value is
    present and finite, the gate flag is a true boolean, the samples are distinct and the parent matches."""
    bad = None
    if len(q) == 0:
        bad = "no conditional samples"
    elif not np.isfinite(q[NUM].to_numpy(float)).all() or not np.isfinite(row[PARENT].to_numpy(float)).all():
        bad = "a missing or non-finite value"
    elif q.gate_pass.dtype != bool or not q.gate_pass.all():
        bad = "a missing or failed gate flag"
    elif q.duplicated(["chain", "iter"]).any():
        bad = "a repeated chain and iteration"
    elif not ((q.di_draw == z).all() and (q.divergent == 0).all() and (q.max_rhat <= 1.01).all()
              and (q.min_ess_bulk >= 400).all() and (q.min_ess_tail >= 400).all()
              and all(np.max(np.abs(q[c] - row[c])) < 1e-9 for c in PARENT)):
        bad = "a failed gate or a parent mismatch"
    if bad:
        raise ValueError(f"{suffix}: conditional fit of sample {z} has {bad}")
    return q


def parent_shares(q, row, ks):
    """For one fixed-onset sample: the calibration gap at the reference (Gy) and, per key, whether the fixed-onset
    model preserves tumor effect, the share of its conditional samples that do, and the share in which both do."""
    ref, di0 = dd_eff(q, 70.0, 35, 47), float(fz.eff_di(row, 70.0, 35, 47))
    out = []
    for k in ks:
        dd, di = dd_eff(q, *k) - ref, float(fz.eff_di(row, *k)) - di0
        if not (np.isfinite(dd).all() and np.isfinite(di) and np.isfinite(ref).all()):
            raise ValueError(f"a tumor effect is not finite at {k}")
        out.append([float(di >= -fz.EPS), float(np.mean(dd >= -fz.EPS)), float(np.mean((dd >= -fz.EPS) & (di >= -fz.EPS)))])
    return float(np.max(np.abs(ref - di0))), out


def one(app, arch, suffix, n_parents):
    sub = os.path.join("fit", "output_refit_2026_10_25c_" + suffix)
    sd = f"dd_calibrated_onset7_n{n_parents}"
    d = os.path.join(arch, sub, sd)
    for nm in ("summary.json", "identity.json"):
        if json.load(open(os.path.join(d, nm))) != json.load(open(os.path.join(app, sub, sd, nm))):
            raise ValueError(f"{suffix}: archive {nm} differs from the record in the calculator repository")
    ident = json.load(open(os.path.join(d, "identity.json")))
    parent = os.path.join(arch, sub, "di_primary", "draws_params.csv")
    if hashlib.sha256(open(parent, "rb").read()).hexdigest() != ident["parent_di_draws_sha256"]:
        raise ValueError(f"{suffix}: the fixed-onset archive is not the parent of the dose-dependent fits")
    dr = pd.read_csv(parent)
    if len(dr) != 8000 or not np.isfinite(dr[PARENT].to_numpy(float)).all() or dr.duplicated(["chain__", "iter__"]).any():
        raise ValueError(f"{suffix}: expected 8,000 distinct, complete fixed-onset samples")
    ks, per, count, gap = keys(), [], 0, 0.0
    for z in np.rint(np.linspace(0, 7999, n_parents)).astype(int):
        q = checked_children(pd.read_csv(os.path.join(d, f"di_draw_{z:05}.csv"), usecols=COLS), dr.iloc[z], z, suffix)
        count += len(q)
        g, shares = parent_shares(q, dr.iloc[z], ks)
        gap = max(gap, g)
        per.append(shares)
    if count != json.load(open(os.path.join(d, "summary.json")))["n_pooled"] or not gap <= 1e-4:
        raise ValueError(f"{suffix}: incomplete archive or calibration gap {gap:.3g} Gy")
    y, full0, out = np.asarray(per), fz.eff_di(dr, 70.0, 35, 47), []
    if y.shape != (n_parents, len(ks), 3) or not np.isfinite(y).all():
        raise ValueError(f"{suffix}: a share is missing")
    for i, k in enumerate(ks):
        out.append(dict(clock=suffix, parents=n_parents, D=k[0], n=k[1], T=k[2],
                        di_all_pct=100 * float(np.mean(fz.eff_di(dr, *k) - full0 >= -fz.EPS)),
                        di_parents_pct=100 * y[:, i, 0].mean(), dd_pct=100 * y[:, i, 1].mean(), both_pct=100 * y[:, i, 2].mean(),
                        dd_se_pct=100 * y[:, i, 1].std(ddof=1) / np.sqrt(n_parents)))
    print(f"{suffix}: {count:,} conditional rows, calibration gap {gap:.2e} Gy", flush=True)
    return out


def main(app, arch, out_dir):
    rows = one(app, arch, "main", 1000) + one(app, arch, "nominal_clock", 200)
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "clock_sensitivity.csv")
    pd.DataFrame(rows).to_csv(path, index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    print("written", path)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
