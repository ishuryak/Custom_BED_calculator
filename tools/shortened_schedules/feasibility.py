#!/usr/bin/env python3
"""Shortened schedules scored on three endpoints: tumor control, acute mucositis, late effects.

Usage: python3 feasibility.py DRAWS_DIR OUT_DIR
  DRAWS_DIR holds tumor_di_primary.csv, tumor_dd_primary.csv, early_fit_draws.csv
  (the posterior samples shipped with the calculator). Writes to OUT_DIR:
    schedules.csv   eight named schedules against 70 Gy / 35 fractions / 47 days
    probes.csv      seven further prescriptions near the limits, same columns
    window.csv      15 to 35 once-daily fractions at 5 per week: tumor-equivalent doses, the
                    late-equivalent dose, both edges of the acute zone, and every endpoint
                    scored at the operative upper dose U = min(late-equivalent, acute edge)
    hypno.csv       HYPNO test arm against its own control arm, three endpoints
    window_late.csv the dose ranges of window.csv recomputed under three other late assumptions
                    (late alpha/beta 2 Gy, 0.85 Gy, and 3 Gy with the time term), each with its own
                    upper dose limit and the paired share at that limit

Shares of posterior samples: "di" and "dd" are marginal, "both" counts the same paired row
passing under both tumor models (4 dose-dependent rows per fixed-onset sample). A share at a
fixed dose differs from the share with a first crossing below that dose when the effective BED
does not rise steadily with dose (dose-dependent model, about 2% of samples); both are written.

Tumor: effective BED E = B - (R + gT)/alpha (functions in hypno_contrast.py).
Acute, Fowler 2003: BED10 = D(1 + d/10) - (ln2 / (0.35 * 2.5)) * max(0, T_elapsed - 7),
  tolerance zone 59 to 61 Gy10.
Acute, trial fit: E = D + d^2 S/ab - r max(0, T_elapsed - 7), S with repair half-time 3.2 h,
  log odds ratio of severe mucositis = kappa * (E - E_reference).
Late: EQD2 = D (b + d) / (b + 2), b = 3 Gy (assumed range 2 to 4.5), no time factor.
  Sensitivity: b = 0.85 Gy, and a time term that subtracts 0.29 Gy EQD2 per day of course
  length beyond day 21 (a shorter course then scores higher, which means less late tolerance).
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hypno_contrast import eff_di, eff_dd, load_tumor  # noqa: E402

REF = dict(D=70.0, n=35, fpw=5)
FOWLER = dict(ab=10.0, rate=np.log(2) / (0.35 * 2.5), Tk=7.0, zone=(59.0, 61.0))
EARLY_TK, EARLY_H = 7.0, 3.2
LATE_AB, LATE_AB_RANGE, LATE_LOW_AB, LATE_K, LATE_ONSET = 3.0, (2.0, 4.5), 0.85, 0.29, 21.0

# name, total dose (Gy), fractions, fractions per week
SCHEDULES = [
    ("70 Gy / 35 fx, 6 per week", 70.0, 35, 6),
    ("66 Gy / 33 fx, 6 per week", 66.0, 33, 6),
    ("65 Gy / 30 fx", 65.0, 30, 5),
    ("60 Gy / 30 fx", 60.0, 30, 5),
    ("60 Gy / 25 fx", 60.0, 25, 5),
    ("55 Gy / 20 fx", 55.0, 20, 5),
    ("54 Gy / 18 fx", 54.0, 18, 5),
    ("46.5 Gy / 15 fx", 46.5, 15, 5),
]
PROBES = [("66 Gy / 30 fx", 66.0, 30, 5), ("67 Gy / 30 fx", 67.0, 30, 5), ("62.5 Gy / 25 fx", 62.5, 25, 5),
          ("63 Gy / 25 fx", 63.0, 25, 5), ("56 Gy / 20 fx", 56.0, 20, 5), ("57 Gy / 20 fx", 57.0, 20, 5),
          ("58 Gy / 20 fx", 58.0, 20, 5)]
HYPNO = dict(test=(55.0, 20, 5), control=(66.0, 33, 6), control_lrc=0.512,
             muc_events=(190, 208), muc_patients=(373, 380))   # grade 3 or worse mucositis, test and control
EPS = 1e-10  # equality with the reference counts as preserved


def treatment_days(m, fpw):
    """Calendar days (1 = first Monday) of m once-daily fractions, fpw per week."""
    days, day = [], 0
    while len(days) < m:
        day += 1
        if (day - 1) % 7 + 1 <= fpw:
            days.append(day)
    return np.array(days)


def repair_sum(days, h=EARLY_H):
    t = 24.0 * (days - days[0])
    return float(np.exp(-np.log(2) / h * np.abs(t[:, None] - t[None, :])).sum())


def early_fit_E(D, m, days, ab, r):
    d = D / m
    return D + d * d * repair_sum(days) / ab - r * max(0.0, (days[-1] - 1) - EARLY_TK)


def fowler_bed(D, m, T):
    return D * (1 + D / m / FOWLER["ab"]) - FOWLER["rate"] * max(0.0, (T - 1) - FOWLER["Tk"])


def late_eqd2(D, m, T, b=LATE_AB, k=0.0):
    return D * (b + D / m) / (b + 2) - k * max(0.0, T - LATE_ONSET)


def q(x):
    lo, med, hi = np.percentile(x, [2.5, 50, 97.5])
    return med, lo, hi


def odds_ratio_wald(a, n1, c, n2, add=0.0):
    """Odds ratio of a/n1 against c/n2 with a log-Wald 95% interval. add: count added to every cell."""
    a, b, c, d = a + add, n1 - a + add, c + add, n2 - c + add
    lor, se = np.log(a * d / (b * c)), np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return tuple(float(np.exp(lor + z * se)) for z in (0.0, -1.959964, 1.959964))


def paired_di(did, dd):
    """Fixed-onset samples repeated in the row order of the dose-dependent file."""
    return did.set_index("di_draw").loc[dd["di_draw"].values].reset_index()


def score(D, m, fpw, ref, did, dd, ef):
    """All endpoint contrasts of schedule (D, m, fpw) against schedule ref = (D, m, fpw)."""
    days, rdays = treatment_days(m, fpw), treatment_days(ref[1], ref[2])
    T, rT = int(days[-1]), int(rdays[-1])
    out = dict(D=D, n=m, dose_per_fraction=D / m, fpw=fpw, T=T)
    for tag, f, p in (("di", eff_di, did), ("dd", eff_dd, dd)):
        dE = f(p, D, m, T) - f(p, ref[0], ref[1], rT)
        out[f"tumor_{tag}"], out[f"tumor_{tag}_lo"], out[f"tumor_{tag}_hi"] = q(dE)
        out[f"tumor_{tag}_p_loss3"] = float(np.mean(dE < -3.0))
        out[f"tumor_{tag}_share"] = float(np.mean(dE >= -EPS))
    pd_ = paired_di(did, dd)
    both = (np.asarray(eff_di(pd_, D, m, T) - eff_di(pd_, ref[0], ref[1], rT)) >= -EPS) & \
        (np.asarray(eff_dd(dd, D, m, T) - eff_dd(dd, ref[0], ref[1], rT)) >= -EPS)
    out["tumor_both_count"], out["tumor_both_share"] = int(both.sum()), float(both.mean())
    out["fowler_bed"], out["fowler_ref"] = fowler_bed(D, m, T), fowler_bed(ref[0], ref[1], rT)
    dEe = early_fit_E(D, m, days, ef["ab_e"].values, ef["r_e"].values) - \
        early_fit_E(ref[0], ref[1], rdays, ef["ab_e"].values, ef["r_e"].values)
    out["early_fit"], out["early_fit_lo"], out["early_fit_hi"] = q(dEe)
    out["muc_or"], out["muc_or_lo"], out["muc_or_hi"] = q(np.exp(ef["kappa"].values * dEe))
    out["late"] = late_eqd2(D, m, T) - late_eqd2(ref[0], ref[1], rT)
    ends = [late_eqd2(D, m, T, b) - late_eqd2(ref[0], ref[1], rT, b) for b in LATE_AB_RANGE]
    out["late_lo"], out["late_hi"] = min(ends), max(ends)
    out["late_low_ab"] = late_eqd2(D, m, T, LATE_LOW_AB) - late_eqd2(ref[0], ref[1], rT, LATE_LOW_AB)
    out["late_time"] = late_eqd2(D, m, T, k=LATE_K) - late_eqd2(ref[0], ref[1], rT, k=LATE_K)
    return out


def late_isoeffective_dose(m, ref_D=REF["D"], ref_n=REF["n"], b=LATE_AB):
    """Total dose in m fractions with the same late BED as the reference (no time factor)."""
    bed = ref_D * (1 + ref_D / ref_n / b)
    d = (-b + np.sqrt(b * b + 4 * b * bed / m)) / 2
    return m * d


def late_limit_dose(m, T, b=LATE_AB, k=0.0):
    """Total dose in m fractions over T days whose late score, late_eqd2(D, m, T, b, k), equals that of
    the reference (70 Gy / 35 fractions / 47 days). With k = 0 it is late_isoeffective_dose(m, b=b)."""
    L = late_eqd2(REF["D"], REF["n"], 47, b, k) + k * max(0.0, T - LATE_ONSET)   # EQD2 the candidate may deliver
    return float(2 * (b + 2) * L / (b + np.sqrt(b * b + 4 * (b + 2) * L / m)))


# name, late alpha/beta (Gy), time coefficient (Gy EQD2 per day): one assumption changes at a time
LATE_SCENARIOS = (("ab2", LATE_AB_RANGE[0], 0.0), ("low_ab", LATE_LOW_AB, 0.0), ("time", LATE_AB, LATE_K))


def both_share(D, m, T, did, dd):
    """Share of paired samples in which (D, m, T) preserves the tumor effect of the reference under both models."""
    pd_ = paired_di(did, dd)
    ok = (np.asarray(eff_di(pd_, D, m, T) - eff_di(pd_, REF["D"], REF["n"], 47)) >= -EPS) & \
        (np.asarray(eff_dd(dd, D, m, T) - eff_dd(dd, REF["D"], REF["n"], 47)) >= -EPS)
    return float(ok.mean())


def late_sensitivity_row(w, did, dd, step=0.05):
    """The decision of one window row under other late assumptions. H is the higher of the two median
    tumor-equivalent doses, U the upper dose limit, W = U - H (negative: a shortfall). Each scenario gets
    its own late-equivalent dose, its own U with the 61 Gy acute edge, and the paired share AT THAT U.
    grid61: total doses on a grid of `step` Gy per fraction inside the primary range [H, U61]."""
    m, T = int(w["n"]), int(w["T"])
    H = max(w["D_tumor_di"], w["D_tumor_dd"])
    out = dict(n=m, T=T, H=H, U61=w["U61"], W61=w["U61"] - H, both_U61=w["p_pass_both_U61"], U59=w["U59"], W59=w["U59"] - H,
               both_U59=w["p_pass_both_U59"])
    for name, b, k in LATE_SCENARIOS:
        Dl = late_limit_dose(m, T, b, k)
        U = min(Dl, w["D_acute61"])
        out.update({f"D_late_{name}": Dl, f"U_{name}": U, f"W_{name}": U - H, f"limit_{name}": "late" if Dl <= w["D_acute61"] else "acute",
                    f"both_U_{name}": both_share(U, m, T, did, dd)})
    lo, hi = int(np.ceil(H / (m * step) - 1e-9)), int(np.floor(w["U61"] / (m * step) + 1e-9))
    out["grid61"] = " ".join(f"{m * step * j:g}" for j in range(lo, hi + 1))
    return out


def tumor_isoeffective_dose(f, p, m, T, ref, lo=20.0, hi=120.0, step=0.25):
    """Per posterior sample, the smallest total dose in m fractions over T days whose effective
    BED reaches that of the reference schedule ref = (D, n, T). In the dose-dependent model a
    small share of samples has an effective BED that does not rise steadily with dose, so the
    first crossing is located on a grid and refined by bisection. NaN: not reached below hi."""
    target = np.asarray(f(p, ref[0], ref[1], ref[2]))
    n = len(p)
    ev = lambda D: np.asarray(f(p, D, m, T)) - target  # noqa: E731
    grid = np.arange(lo, hi + step / 2, step)
    a, b, found = np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, bool)
    prev = ev(np.full(n, grid[0]))
    if not (prev < 0).all():
        raise ValueError("the lowest dose already reaches the reference")
    for g0, g1 in zip(grid[:-1], grid[1:]):
        cur = ev(np.full(n, g1))
        hit = (~found) & (cur >= 0)
        a[hit], b[hit] = g0, g1
        found |= hit
        prev = cur
    for _ in range(40):
        mid = (a + b) / 2
        below = ev(np.where(found, mid, lo)) < 0
        a, b = np.where(found & below, mid, a), np.where(found & ~below, mid, b)
    return (a + b) / 2


def fowler_limit_dose(m, T, bed):
    """Total dose in m fractions over T days at which the Fowler acute BED equals bed (Gy10)."""
    need = bed + FOWLER["rate"] * max(0.0, (T - 1) - FOWLER["Tk"])
    ab = FOWLER["ab"]
    return m * (-ab + np.sqrt(ab * ab + 4 * ab * need / m)) / 2


def load(draws_dir):
    """Validated draws: (1,000 distinct fixed-onset samples, 4,000 paired dose-dependent rows,
    4,000 mucositis-fit rows). Raises ValueError when a file is damaged or the files are unpaired."""
    di, dd = load_tumor(draws_dir)
    ef = pd.read_csv(os.path.join(draws_dir, "early_fit_draws.csv"))
    cols = ["ab_e", "r_e", "kappa", "gamma"]
    if not set(cols) <= set(ef.columns) or len(ef) != 4000:
        raise ValueError("mucositis draws: expected 4,000 rows with columns " + ", ".join(cols))
    if not np.isfinite(ef[cols].to_numpy(float)).all() or not (ef[cols[:3]] > 0).all().all():
        raise ValueError("mucositis draws: a value is missing, infinite or not positive")
    return di.drop_duplicates("di_draw").reset_index(drop=True), dd, ef


def window_row(m, ref, did, dd, ef):
    """One number of fractions at 5 per week: limits, tumor-equivalent doses, and scores at the caps."""
    if tuple(ref) != (REF["D"], REF["n"], REF["fpw"]):
        # the late-equivalent dose and the tumor target below are those of the standard reference
        raise ValueError("window_row is defined for the reference 70 Gy / 35 fractions at 5 per week only")
    zone = FOWLER["zone"]
    D = float(late_isoeffective_dose(m))
    r = score(D, m, 5, ref, did, dd, ef)          # legacy columns: scored at the late-equivalent dose D
    T = r["T"]
    r["D_late_ab2"] = float(late_isoeffective_dose(m, b=LATE_AB_RANGE[0]))
    r["D_late_ab45"] = float(late_isoeffective_dose(m, b=LATE_AB_RANGE[1]))
    r["D_acute59"], r["D_acute61"] = float(fowler_limit_dose(m, T, zone[0])), float(fowler_limit_dose(m, T, zone[1]))
    for tag, f, p in (("di", eff_di, did), ("dd", eff_dd, dd)):
        Dt = tumor_isoeffective_dose(f, p, m, T, (REF["D"], REF["n"], 47))
        r[f"D_tumor_{tag}_undefined"] = float(np.mean(np.isnan(Dt)))
        Dt = np.where(np.isnan(Dt), np.inf, Dt)   # no crossing stays in the denominator as a failure
        r[f"D_tumor_{tag}"], r[f"D_tumor_{tag}_lo"], r[f"D_tumor_{tag}_hi"] = q(Dt)
        r[f"p_window_{tag}"] = float(np.mean(Dt <= min(D, r["D_acute61"])))
    for edge, key in ((zone[1], "61"), (zone[0], "59")):
        U = min(D, r[f"D_acute{key}"])
        u = score(U, m, 5, ref, did, dd, ef)      # every endpoint at the operative cap itself
        r[f"U{key}"] = U
        r[f"limit{key}"] = "late" if D <= r[f"D_acute{key}"] else "acute"
        for tag in ("di", "dd", "both"):
            r[f"p_pass_{tag}_U{key}"] = u[f"tumor_{tag}_share"]
        for k in ("muc_or", "muc_or_lo", "muc_or_hi", "late", "late_low_ab", "late_time", "fowler_bed"):
            r[f"{k}_U{key}"] = u[k]
        r[f"late_ab2_U{key}"] = late_eqd2(U, m, T, LATE_AB_RANGE[0]) - late_eqd2(REF["D"], REF["n"], 47, LATE_AB_RANGE[0])
        # overlap of the two median tumor-equivalent doses with the cap; negative width is a gap, not a range
        r[f"overlap_width{key}"] = U - max(r["D_tumor_di"], r["D_tumor_dd"])
    return r


def hypno_row(did, dd, ef):
    """HYPNO test arm against its own control arm. The tumor ratio exp(-alpha dE) is a structural model
    ratio (see hypno_contrast.py). Observed mucositis odds ratio: from the published counts."""
    (D, m, k), ref = HYPNO["test"], HYPNO["control"]
    h = score(D, m, k, ref, did, dd, ef)
    days, rdays = treatment_days(m, k), treatment_days(ref[1], ref[2])
    for tag, f, p in (("di", eff_di, did), ("dd", eff_dd, dd)):
        dE = np.asarray(f(p, D, m, int(days[-1])) - f(p, ref[0], ref[1], int(rdays[-1])))
        ratio = np.exp(-p["alpha"].values * dE)
        h[f"ratio_{tag}"], h[f"ratio_{tag}_lo"], h[f"ratio_{tag}_hi"] = q(ratio)
        h[f"lrc_pp_{tag}"], h[f"lrc_pp_{tag}_lo"], h[f"lrc_pp_{tag}_hi"] = q(100 * (HYPNO["control_lrc"] ** ratio - HYPNO["control_lrc"]))
    dEe = early_fit_E(D, m, days, ef["ab_e"].values, ef["r_e"].values) - \
        early_fit_E(ref[0], ref[1], rdays, ef["ab_e"].values, ef["r_e"].values)
    # sensitivity to coding: one step less of planned chemotherapy applied to every patient of the test arm
    h["muc_or_chemo"], h["muc_or_chemo_lo"], h["muc_or_chemo_hi"] = q(np.exp(ef["kappa"].values * dEe - ef["gamma"].values))
    (a, c), (n1, n2) = HYPNO["muc_events"], HYPNO["muc_patients"]
    h["obs_muc_or"], h["obs_muc_or_lo"], h["obs_muc_or_hi"] = odds_ratio_wald(a, n1, c, n2)
    h["obs_muc_or_half"], h["obs_muc_or_half_lo"], h["obs_muc_or_half_hi"] = odds_ratio_wald(a, n1, c, n2, add=0.5)
    return h


def main(draws_dir, out_dir):
    did, dd, ef = load(draws_dir)
    os.makedirs(out_dir, exist_ok=True)
    ref = (REF["D"], REF["n"], REF["fpw"])
    keys = [(D, m, fpw) for _, D, m, fpw in SCHEDULES + PROBES]
    if len(set(keys)) != len(keys):
        raise ValueError("schedule keys (dose, fractions, fractions per week) are not unique")
    rows = [dict(name=nm, **score(D, m, fpw, ref, did, dd, ef)) for nm, D, m, fpw in SCHEDULES]
    probes = [dict(name=nm, **score(D, m, fpw, ref, did, dd, ef)) for nm, D, m, fpw in PROBES]
    win = [window_row(m, ref, did, dd, ef) for m in range(15, 36)]
    h = hypno_row(did, dd, ef)
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "schedules.csv"), index=False)
    pd.DataFrame(probes).to_csv(os.path.join(out_dir, "probes.csv"), index=False)
    pd.DataFrame(win).to_csv(os.path.join(out_dir, "window.csv"), index=False)
    pd.DataFrame([late_sensitivity_row(w, did, dd) for w in win]).to_csv(os.path.join(out_dir, "window_late.csv"), index=False)
    pd.DataFrame([dict(name="HYPNO: 55 Gy / 20 fx against 66 Gy / 33 fx at 6 per week", **h)]).to_csv(
        os.path.join(out_dir, "hypno.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.precision", 2)
    print(pd.DataFrame(rows + probes).drop(columns=["D", "n", "fpw"]).to_string())
    print(pd.DataFrame(win)[["n", "T", "D", "D_acute59", "D_acute61", "U61", "limit61", "D_tumor_di", "D_tumor_dd",
                             "overlap_width61", "overlap_width59", "p_pass_di_U61", "p_pass_dd_U61", "p_pass_both_U61",
                             "p_pass_both_U59", "muc_or_U61", "late_U61"]].to_string())
    print(pd.Series(h).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
