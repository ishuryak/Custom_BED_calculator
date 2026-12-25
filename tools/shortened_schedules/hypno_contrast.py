"""Effective tumor BED contrasts from the shipped posterior draws.

Usage: python3 hypno_contrast.py DRAWS_DIR OUT_DIR
DRAWS_DIR holds tumor_di_primary.csv and tumor_dd_primary.csv (row-paired).
Writes contrasts.csv and prints a summary. Model equations: refit explainer,
Section 1.5 (dose-independent, DI, and calibrated dose-dependent, DD).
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

def main(draws_dir, out_dir):
    di = pd.read_csv(os.path.join(draws_dir, "tumor_di_primary.csv"))
    dd = pd.read_csv(os.path.join(draws_dir, "tumor_dd_primary.csv"))
    assert len(di) == len(dd) == 4000 and (di.di_draw.values == dd.di_draw.values).all()
    assert np.allclose(di.alpha, dd.alpha) and np.allclose(di.ab, dd.ab)
    did = di.drop_duplicates("di_draw")           # 1,000 distinct DI draws
    assert len(did) == 1000
    rows = []
    for a, b in PAIRS:
        for model, p, f in (("DI", did, eff_di), ("DD", dd, eff_dd)):
            d = f(p, *SCHED[a]) - f(p, *SCHED[b])
            r = dict(contrast=f"{a} minus {b}", model=model, quantity="delta_eff_BED_Gy", **summ(d))
            rows.append(r)
            if a.startswith("hypno_test") and b.startswith("hypno_control"):
                # ratio of -log(control probability): exp(-alpha * delta)
                hr = np.exp(-p["alpha"].values * d)
                rows.append(dict(contrast=r["contrast"], model=model, quantity="ratio_minus_log_control", **summ(hr)))
                for base in (0.512,):   # observed 3-year control in the HYPNO control arm
                    pp = 100 * (np.exp(np.log(base) * hr) - base)
                    rows.append(dict(contrast=r["contrast"], model=model,
                                     quantity=f"control_difference_pp_at_control_{base}", **summ(pp)))
                    rows.append(dict(contrast=r["contrast"], model=model,
                                     quantity="share_draws_ratio_above_1.30", median=float(np.mean(hr > 1.30)),
                                     lo95=np.nan, hi95=np.nan, lo80=np.nan, hi80=np.nan))
    out = pd.DataFrame(rows)
    os.makedirs(out_dir, exist_ok=True)
    out.to_csv(os.path.join(out_dir, "contrasts.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(out.round(3).to_string(index=False))

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
