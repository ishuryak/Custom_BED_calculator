"""Effective tumor BED contrasts from the shipped posterior draws.

Usage: python3 hypno_contrast.py DRAWS_DIR OUT_DIR
DRAWS_DIR holds tumor_di_primary.csv and tumor_dd_primary.csv (row-paired).
Writes contrasts.csv and prints a summary. Model equations: refit explainer,
Section 1.5 (dose-independent, DI, and calibrated dose-dependent, DD).

exp(-alpha * delta E) is reported as a structural model ratio: the ratio of -log(control
probability) of two schedules with equal baselines. It equals a hazard ratio only under
proportional hazards at one horizon, and it is not a noninferiority test.
"""
import sys, os
import numpy as np, pandas as pd

def smax(x, k=3.0):
    return np.logaddexp(0.0, k * x) / k

def eff_di(p, D, n, T):
    B = D + D * (D / n) / p["ab"]
    return B - (p["lambda"] * smax(T - p["Tk"]) + p["g"] * T) / p["alpha"]

def eff_dd(p, D, n, T):
    B = D + D * (D / n) / p["ab"]
    pk = 1.0 - np.exp(-p["alpha"] * B / T)
    onset = p["c_over_alpha"] * T / B
    return B - (p["lambda"] * pk * smax(T - onset) + p["g"] * T) / p["alpha"]

SCHED = {  # name: (total dose Gy, fractions, overall time d)
    "ref_70_35_47d": (70.0, 35, 47.0),
    "hypno_test_55_20_26d": (55.0, 20, 26.0),
    "hypno_control_66_33_38d": (66.0, 33, 38.0),
    "hyhope_46.5_15_19d": (46.5, 15, 19.0),
    "s_18x3.0_24d": (54.0, 18, 24.0),
    "s_17x3.05_23d": (51.85, 17, 23.0),
    "s_60_25_33d": (60.0, 25, 33.0),
    "s_65_30_40d": (65.0, 30, 40.0),
    "s_66_33_45d": (66.0, 33, 45.0),
    "s_30x2_40d": (60.0, 30, 40.0),
    "s_70_35_6perweek_40d": (70.0, 35, 40.0),
}
PAIRS = [("hypno_test_55_20_26d", "ref_70_35_47d"),
         ("hypno_control_66_33_38d", "ref_70_35_47d"),
         ("hypno_test_55_20_26d", "hypno_control_66_33_38d"),
         ("hyhope_46.5_15_19d", "ref_70_35_47d")] + [
    (k, "ref_70_35_47d") for k in ("s_18x3.0_24d", "s_17x3.05_23d", "s_60_25_33d", "s_65_30_40d",
                                   "s_66_33_45d", "s_30x2_40d", "s_70_35_6perweek_40d")]

def summ(x):
    q = np.percentile(x, [50, 2.5, 97.5, 10, 90])
    return dict(median=q[0], lo95=q[1], hi95=q[2], lo80=q[3], hi80=q[4])

def load_tumor(draws_dir, n_rows=4000, n_parents=1000, anchor=(70.0, 35, 47.0), tol=1e-4):
    """Read and validate the paired tumor draws. Returns (di, dd), row i of dd fitted given row i of di.
    Raises ValueError on any violated condition, so a damaged file cannot be scored."""
    di = pd.read_csv(os.path.join(draws_dir, "tumor_di_primary.csv"))
    dd = pd.read_csv(os.path.join(draws_dir, "tumor_dd_primary.csv"))

    def need(ok, msg):
        if not ok:
            raise ValueError("tumor draws: " + msg)
    for name, f, cols in (("DI", di, ["alpha", "ab", "lambda", "Tk", "g", "di_draw"]),
                          ("DD", dd, ["alpha", "ab", "lambda", "c_over_alpha", "g", "di_draw", "dd_chain", "dd_iter"])):
        need(set(cols) <= set(f.columns), f"{name} file lacks columns {sorted(set(cols) - set(f.columns))}")
        need(len(f) == n_rows, f"{name} file has {len(f)} rows, expected {n_rows}")
        need(np.isfinite(f[cols].to_numpy(float)).all(), f"{name} file has a missing or infinite value")
        need((f[[c for c in cols if c not in ("di_draw", "dd_chain", "dd_iter")]] > 0).all().all(),
             f"{name} file has a parameter that is not positive")
    need((di["di_draw"].values == dd["di_draw"].values).all(), "the two files are not in the same row order")
    need(di["di_draw"].nunique() == n_parents, f"expected {n_parents} distinct fixed-onset samples")
    need((di.groupby("di_draw").size() == n_rows // n_parents).all(), "a fixed-onset sample does not have exactly 4 rows")
    need((di.groupby("di_draw").nunique() == 1).all().all(), "rows of one fixed-onset sample differ")
    need(not dd.duplicated(["di_draw", "dd_chain", "dd_iter"]).any(), "duplicated dose-dependent sample")
    for c in ("alpha", "ab", "g"):
        need(np.array_equal(di[c].values, dd[c].values), f"{c} differs between the paired files")
    gap = float(np.abs(eff_di(di, *anchor) - eff_dd(dd, *anchor)).max())
    need(gap < tol, f"models differ by {gap:.3g} Gy at the calibration schedule (limit {tol:g})")
    return di, dd


def main(draws_dir, out_dir):
    di, dd = load_tumor(draws_dir)
    did = di.drop_duplicates("di_draw")           # 1,000 distinct DI draws
    rows = []
    for a, b in PAIRS:
        for model, p, f in (("DI", did, eff_di), ("DD", dd, eff_dd)):
            d = f(p, *SCHED[a]) - f(p, *SCHED[b])
            r = dict(contrast=f"{a} minus {b}", model=model, quantity="delta_eff_BED_Gy", **summ(d))
            rows.append(r)
            if a.startswith("hypno_test") and b.startswith("hypno_control"):
                # structural ratio of -log(control probability): exp(-alpha * delta)
                hr = np.exp(-p["alpha"].values * d)
                rows.append(dict(contrast=r["contrast"], model=model, quantity="ratio_minus_log_control", **summ(hr)))
                base = 0.512                      # observed 3-year control in the HYPNO control arm
                pp = 100 * (np.exp(np.log(base) * hr) - base)
                rows.append(dict(contrast=r["contrast"], model=model,
                                 quantity=f"control_difference_pp_at_control_{base}", **summ(pp)))
    out = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    out.to_csv(os.path.join(out_dir, "contrasts.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(out.round(3).to_string(index=False))

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
