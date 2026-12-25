"""Checks of tools/shortened_schedules/feasibility.py. Run: python3 -m pytest tests/python/test_shortened_schedules.py -q
(from the repository root, which is also where the posterior samples and the fixture are read from)."""
import json, os, sys
import numpy as np, pandas as pd, pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools", "shortened_schedules"))
import feasibility as fz

APP = ROOT


def test_calendar_reproduces_known_overall_times():
    for m, fpw, T in ((35, 5, 47), (20, 5, 26), (33, 6, 38), (15, 5, 19), (18, 5, 24), (25, 5, 33), (30, 5, 40), (35, 6, 40)):
        assert fz.treatment_days(m, fpw)[-1] == T


def test_early_evaluator_matches_calculator_fixture():
    fx = json.load(open(os.path.join(APP, "tests", "testthat", "fixtures", "early_fit_evaluator.json")))
    assert fx["Tk"] == fz.EARLY_TK and fx["halftime_h"] == fz.EARLY_H
    n = 0
    for c in fx["cases"]:
        if c["calendar"]["skip_days"] or c["calendar"]["start_weekday"] != 1:
            continue
        days = fz.treatment_days(c["m"], c["calendar"]["fx_per_week"])
        assert list(days) == c["days"]
        assert fz.early_fit_E(c["m"] * c["d"], c["m"], days, c["ab"], c["r"]) == pytest.approx(c["E"], abs=1e-9)
        n += 1
    assert n >= 6


def test_fowler_reference_and_hypno_values():
    assert fz.fowler_bed(70, 35, 47) == pytest.approx(84 - np.log(2) / 0.875 * 39, abs=1e-12)
    assert 53.0 < fz.fowler_bed(70, 35, 47) < 53.2
    assert fz.fowler_bed(55, 20, 26) == pytest.approx(70.125 - np.log(2) / 0.875 * 18, abs=1e-12)


def test_late_isoeffective_dose_has_equal_late_bed():
    for m in (15, 20, 28, 35):
        D = fz.late_isoeffective_dose(m)
        assert D * (1 + D / m / 3) == pytest.approx(70 * (1 + 2 / 3), abs=1e-9)
        assert fz.late_eqd2(D, m, 47) == pytest.approx(70.0, abs=1e-9)
    assert fz.late_isoeffective_dose(35) == pytest.approx(70.0)


def test_late_sensitivity_terms():
    assert fz.late_eqd2(55, 20, 26) - fz.late_eqd2(66, 33, 38) == pytest.approx(-2.75)
    # a 26-day course loses 5 days of time credit, a 47-day course 26 days
    assert fz.late_eqd2(55, 20, 26, k=0.29) - fz.late_eqd2(70, 35, 47, k=0.29) == pytest.approx(63.25 - 70 + 0.29 * 21)


def test_scores_reproduce_recorded_tumor_contrasts_and_reference_is_zero():
    did, dd, ef = fz.load(os.path.join(APP, "draws"))
    ref = (70.0, 35, 5)
    z = fz.score(70.0, 35, 5, ref, did, dd, ef)
    for k in ("tumor_di", "tumor_dd", "early_fit", "late", "late_low_ab", "late_time"):
        assert z[k] == pytest.approx(0.0, abs=1e-12)
    assert z["muc_or"] == pytest.approx(1.0)
    s = fz.score(55.0, 20, 5, ref, did, dd, ef)       # values recorded in the calculator repository
    assert s["tumor_di"] == pytest.approx(-1.949, abs=2e-3) and s["tumor_di_lo"] == pytest.approx(-5.617, abs=2e-3)
    assert s["tumor_dd"] == pytest.approx(-3.265, abs=2e-3)
    h = fz.score(55.0, 20, 5, (66.0, 33, 6), did, dd, ef)
    old = pd.read_csv(os.path.join(ROOT, "tools", "shortened_schedules", "output", "contrasts.csv"))
    assert h["tumor_di"] == pytest.approx(-4.78, abs=0.01) and h["tumor_dd"] == pytest.approx(-3.03, abs=0.01)
    assert len(old) > 0


def test_isoeffective_doses_return_the_target_and_the_reference():
    did, dd, ef = fz.load(os.path.join(APP, "draws"))
    for f, p in ((fz.eff_di, did), (fz.eff_dd, dd)):
        D = fz.tumor_isoeffective_dose(f, p, 35, 47, (70.0, 35, 47))
        assert np.mean(np.abs(D - 70.0) < 1e-6) > 0.97              # the reference maps to itself
        D20 = fz.tumor_isoeffective_dose(f, p, 20, 26, (70.0, 35, 47))
        ok = ~np.isnan(D20)
        assert ok.mean() > 0.97
        assert np.allclose(np.asarray(f(p, np.where(ok, D20, 60.0), 20, 26))[ok], np.asarray(f(p, 70.0, 35, 47))[ok], atol=1e-6)
    assert not np.isnan(fz.tumor_isoeffective_dose(fz.eff_di, did, 20, 26, (70.0, 35, 47))).any()
    # 55 Gy in 20 fractions is below the median tumor-isoeffective dose in both models (its contrast is negative)
    assert np.median(fz.tumor_isoeffective_dose(fz.eff_di, did, 20, 26, (70.0, 35, 47))) > 55.0
    for bed in (59.0, 61.0):
        assert fz.fowler_bed(fz.fowler_limit_dose(20, 26, bed), 20, 26) == pytest.approx(bed, abs=1e-9)


def test_shipped_outputs_match_a_fresh_run(tmp_path):
    fz.main(os.path.join(ROOT, "draws"), str(tmp_path))
    for name in ("schedules.csv", "window.csv", "hypno.csv"):
        a = pd.read_csv(os.path.join(ROOT, "tools", "shortened_schedules", "output", name))
        b = pd.read_csv(tmp_path / name)
        assert list(a.columns) == list(b.columns)
        num = a.select_dtypes("number").columns
        assert np.allclose(a[num].values, b[num].values, rtol=1e-9, atol=1e-9, equal_nan=True)
