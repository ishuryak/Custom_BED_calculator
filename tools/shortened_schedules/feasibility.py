#!/usr/bin/env python3
"""Shortened schedules scored on three endpoints: tumor control, acute mucositis, late effects.

Usage: python3 feasibility.py DRAWS_DIR OUT_DIR
  DRAWS_DIR holds tumor_di_primary.csv, tumor_dd_primary.csv, early_fit_draws.csv
  (the posterior samples shipped with the calculator). Writes to OUT_DIR:
    schedules.csv   named schedules against 70 Gy / 35 fractions / 47 days
    window.csv      15 to 35 once-daily fractions at 5 per week, total dose chosen to
                    keep the late BED (alpha/beta 3 Gy) equal to the reference
    hypno.csv       HYPNO test arm against its own control arm, three endpoints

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
from hypno_contrast import eff_di, eff_dd  # noqa: E402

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


def score(D, m, fpw, ref, did, dd, ef):
    """All endpoint contrasts of schedule (D, m, fpw) against schedule ref = (D, m, fpw)."""
    days, rdays = treatment_days(m, fpw), treatment_days(ref[1], ref[2])
    T, rT = int(days[-1]), int(rdays[-1])
    out = dict(D=D, n=m, dose_per_fraction=D / m, fpw=fpw, T=T)
    for tag, f, p in (("di", eff_di, did), ("dd", eff_dd, dd)):
        dE = f(p, D, m, T) - f(p, ref[0], ref[1], rT)
        out[f"tumor_{tag}"], out[f"tumor_{tag}_lo"], out[f"tumor_{tag}_hi"] = q(dE)
        out[f"tumor_{tag}_p_loss3"] = float(np.mean(dE < -3.0))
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
    assert (prev < 0).all(), "the lowest dose already reaches the reference"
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
    di = pd.read_csv(os.path.join(draws_dir, "tumor_di_primary.csv"))
    dd = pd.read_csv(os.path.join(draws_dir, "tumor_dd_primary.csv"))
    ef = pd.read_csv(os.path.join(draws_dir, "early_fit_draws.csv"))
    assert len(di) == 4000 and len(dd) == 4000 and len(ef) == 4000, "expected 4,000 rows per file"
    assert (di["di_draw"].values == dd["di_draw"].values).all(), "tumor files are not paired"
    did = di.drop_duplicates("di_draw")
    assert len(did) == 1000, "expected 1,000 distinct fixed-onset samples"
    assert (ef[["ab_e", "r_e", "kappa"]] > 0).all().all()
    return did, dd, ef


def main(draws_dir, out_dir):
    did, dd, ef = load(draws_dir)
    os.makedirs(out_dir, exist_ok=True)
    ref = (REF["D"], REF["n"], REF["fpw"])
    rows = [dict(name=nm, **score(D, m, fpw, ref, did, dd, ef)) for nm, D, m, fpw in SCHEDULES]
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "schedules.csv"), index=False)
    win = []
    for m in range(15, 36):
        D = float(late_isoeffective_dose(m))
        r = score(D, m, 5, ref, did, dd, ef)
        r["D_late_ab2"] = float(late_isoeffective_dose(m, b=LATE_AB_RANGE[0]))
        r["D_late_ab45"] = float(late_isoeffective_dose(m, b=LATE_AB_RANGE[1]))
        for tag, f, p in (("di", eff_di, did), ("dd", eff_dd, dd)):
            Dt = tumor_isoeffective_dose(f, p, m, r["T"], (REF["D"], REF["n"], 47))
            r[f"D_tumor_{tag}_undefined"] = float(np.mean(np.isnan(Dt)))
            Dt = np.where(np.isnan(Dt), np.inf, Dt)
            r[f"D_tumor_{tag}"], r[f"D_tumor_{tag}_lo"], r[f"D_tumor_{tag}_hi"] = q(Dt)
            r[f"p_window_{tag}"] = float(np.mean(Dt <= min(D, fowler_limit_dose(m, r["T"], FOWLER["zone"][1]))))
        r["D_acute59"] = float(fowler_limit_dose(m, r["T"], FOWLER["zone"][0]))
        r["D_acute61"] = float(fowler_limit_dose(m, r["T"], FOWLER["zone"][1]))
        win.append(r)
    pd.DataFrame(win).to_csv(os.path.join(out_dir, "window.csv"), index=False)
    h = score(55.0, 20, 5, (66.0, 33, 6), did, dd, ef)
    pd.DataFrame([dict(name="HYPNO: 55 Gy / 20 fx against 66 Gy / 33 fx at 6 per week", **h)]).to_csv(
        os.path.join(out_dir, "hypno.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.precision", 2)
    print(pd.DataFrame(rows).drop(columns=["D", "n", "fpw"]).to_string())
    print(pd.DataFrame(win)[["n", "T", "D", "D_late_ab2", "D_late_ab45", "D_acute59", "D_acute61", "D_tumor_di",
                             "D_tumor_di_lo", "D_tumor_di_hi", "D_tumor_dd", "D_tumor_dd_lo", "D_tumor_dd_hi",
                             "p_window_di", "p_window_dd", "fowler_bed", "muc_or", "muc_or_lo", "muc_or_hi"]].to_string())
    print(pd.Series(h).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
