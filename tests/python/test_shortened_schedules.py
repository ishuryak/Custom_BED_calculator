"""Checks of tools/shortened_schedules. Run: python3 -m pytest tests/python/test_shortened_schedules.py -q
(from the repository root, which is also where the posterior samples and the fixture are read from)."""
import json, os, shutil, sys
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
    assert h["tumor_di"] == pytest.approx(-4.78, abs=0.01) and h["tumor_dd"] == pytest.approx(-3.03, abs=0.01)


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


# ---- added with the audit of 2026-12-25 -------------------------------------------------------------
OUT = os.path.join(ROOT, "tools", "shortened_schedules", "output")
DRAWS = os.path.join(APP, "draws")


@pytest.fixture(scope="module")
def draws():
    return fz.load(DRAWS)


def _damaged(tmp_path, change):
    """Copy the draw files, apply change(di, dd) and return the folder."""
    for f in ("tumor_di_primary.csv", "tumor_dd_primary.csv", "early_fit_draws.csv"):
        shutil.copy(os.path.join(DRAWS, f), tmp_path / f)
    di, dd = pd.read_csv(tmp_path / "tumor_di_primary.csv"), pd.read_csv(tmp_path / "tumor_dd_primary.csv")
    di, dd = change(di, dd)
    di.to_csv(tmp_path / "tumor_di_primary.csv", index=False)
    dd.to_csv(tmp_path / "tumor_dd_primary.csv", index=False)
    return str(tmp_path)


def _g_times_3(di, dd):
    dd.loc[0, "g"] *= 3
    return di, dd


def _drop_and_duplicate(di, dd):
    dd.iloc[1] = dd.iloc[0]
    return di, dd


def _reorder_one_file(di, dd):
    return di, dd.iloc[::-1].reset_index(drop=True)


def _nan(di, dd):
    dd.loc[5, "lambda"] = np.nan
    return di, dd


def _off_anchor(di, dd):
    dd["c_over_alpha"] *= 1.2
    return di, dd


@pytest.mark.parametrize("change", [_g_times_3, _drop_and_duplicate, _reorder_one_file, _nan, _off_anchor])
def test_damaged_or_unpaired_draws_are_refused(tmp_path, change):
    with pytest.raises(ValueError):
        fz.load(_damaged(tmp_path, change))


def test_calendar_units_and_sign(draws):
    did, dd, ef = draws
    assert fz.treatment_days(33, 5)[-1] == 45 and fz.treatment_days(33, 6)[-1] == 38   # HYPNO control is the 38-day course
    assert fz.fowler_bed(2.0, 1, 1) == pytest.approx(2.4)                              # one fraction: no time credit
    a, b = (55.0, 20, 5), (66.0, 33, 6)
    x, y = fz.score(*a, b, did, dd, ef), fz.score(*b, a, did, dd, ef)
    for k in ("tumor_di", "tumor_dd", "late", "early_fit"):
        assert x[k] == pytest.approx(-y[k], abs=1e-9)                                  # swapping the comparator flips the sign
    assert x["muc_or"] == pytest.approx(1 / y["muc_or"], rel=1e-9)


def test_paired_counts_of_named_prescriptions(draws):
    did, dd, ef = draws
    ref = (70.0, 35, 5)
    for D, m, fpw, n in ((70.0, 35, 5, 4000), (70.0, 35, 6, 4000), (60.0, 25, 5, 471), (55.0, 20, 5, 268),
                         (58.0, 20, 5, 2152), (67.0, 30, 5, 3407), (66.0, 33, 6, 1499)):
        s = fz.score(D, m, fpw, ref, did, dd, ef)
        assert s["tumor_both_count"] == n
        assert s["tumor_both_share"] <= min(s["tumor_di_share"], s["tumor_dd_share"]) + 1e-12
    # the paired count is not the product of the two marginal shares
    s = fz.score(60.0, 25, 5, ref, did, dd, ef)
    assert abs(s["tumor_both_share"] - s["tumor_di_share"] * s["tumor_dd_share"]) > 0.03
    # toxicity at the exact dose: 58 Gy in 20 fractions is inside the acute zone, 67 Gy in 30 exceeds the late limit
    assert 59.0 < fz.score(58.0, 20, 5, ref, did, dd, ef)["fowler_bed"] < 61.0
    assert fz.score(67.0, 30, 5, ref, did, dd, ef)["late"] == pytest.approx(0.127, abs=1e-3)


def test_window_is_scored_at_the_operative_cap(draws):
    did, dd, ef = draws
    ref = (70.0, 35, 5)
    w = {m: fz.window_row(m, ref, did, dd, ef) for m in (15, 18, 20, 25, 30)}
    for m, r in w.items():
        for key in ("59", "61"):
            U = min(r["D"], r[f"D_acute{key}"])
            assert r[f"U{key}"] == U
            u = fz.score(U, m, 5, ref, did, dd, ef)
            assert r[f"muc_or_U{key}"] == u["muc_or"] and r[f"p_pass_both_U{key}"] == u["tumor_both_share"]
            assert u["fowler_bed"] <= float(key) + 1e-9 and u["late"] <= 1e-9
        assert r["p_pass_di_U61"] == pytest.approx(r["p_window_di"], abs=1e-12)      # fixed-onset model rises with dose
    assert [w[m]["limit61"] for m in (30, 25, 20, 18, 15)] == ["late", "late", "acute", "acute", "acute"]
    assert w[25]["limit59"] == "acute" and w[25]["U59"] == pytest.approx(62.952, abs=1e-3)
    assert w[20]["overlap_width61"] == pytest.approx(0.487, abs=1e-3) and w[20]["overlap_width59"] < 0
    assert w[18]["overlap_width61"] == pytest.approx(-0.087, abs=1e-3)               # a gap, not a dose range
    assert w[15]["overlap_width61"] == pytest.approx(-1.374, abs=1e-3)
    assert w[30]["muc_or_U61"] == pytest.approx(1.50, abs=0.01) and w[20]["muc_or_U61"] == pytest.approx(3.00, abs=0.01)
    assert w[25]["muc_or"] != w[25]["muc_or_U59"]                                    # legacy column is at the late-equivalent dose
    assert round(4000 * w[20]["p_pass_both_U61"]) == 2366 and round(4000 * w[20]["p_pass_both_U59"]) == 1352
    assert round(4000 * w[15]["p_pass_both_U61"]) == 1043


def test_first_crossing_can_miss_a_narrow_passing_interval():
    """A coarse grid skips a passing interval 0.06 Gy wide; the dose it returns says nothing about doses between.
    This is why shares are also evaluated at fixed doses (previous test)."""
    cubic = lambda p, D, m, T: np.where(np.asarray(D) == 70.0, 0.0, (D - 55.03) * (D - 55.09) * (D - 63.0)) + 0 * p["x"]  # noqa: E731
    p = pd.DataFrame(dict(x=[0.0, 0.0]))
    coarse = fz.tumor_isoeffective_dose(cubic, p, 20, 26, (70.0, 35, 47), step=0.25)
    fine = fz.tumor_isoeffective_dose(cubic, p, 20, 26, (70.0, 35, 47), step=0.0625)
    assert coarse == pytest.approx(63.0, abs=1e-6) and fine == pytest.approx(55.03, abs=1e-6)
    assert (cubic(p, 57.0, 20, 26) < 0).all()                                        # above the first crossing, yet failing


def test_acute_route_leaves_tumor_fowler_and_late_unchanged(draws):
    did, dd, ef = draws
    ef2 = ef.assign(kappa=ef.kappa * 2, r_e=ef.r_e * 1.3, ab_e=ef.ab_e * 0.8)
    a, b = fz.window_row(20, (70.0, 35, 5), did, dd, ef), fz.window_row(20, (70.0, 35, 5), did, dd, ef2)
    for k in a:
        if k.startswith(("muc_or", "early_fit")):
            assert a[k] != b[k]
        else:
            assert a[k] == b[k], k


def test_observed_hypno_mucositis_odds_ratio():
    assert fz.odds_ratio_wald(190, 373, 208, 380) == pytest.approx((0.85855, 0.64476, 1.14325), abs=1e-5)
    assert fz.odds_ratio_wald(190, 373, 208, 380, add=0.5) == pytest.approx((0.85890, 0.64526, 1.14327), abs=1e-5)


def test_hypno_row_uses_the_trial_control_arm(draws):
    h = fz.hypno_row(*draws)
    assert h["T"] == 26 and fz.HYPNO["control"] == (66.0, 33, 6)
    assert h["ratio_di"] == pytest.approx(1.23, abs=0.005) and h["ratio_dd"] == pytest.approx(1.14, abs=0.005)
    assert h["lrc_pp_di"] == pytest.approx(-7.32, abs=0.01) and h["lrc_pp_dd"] == pytest.approx(-4.63, abs=0.01)
    assert h["muc_or"] == pytest.approx(1.54, abs=0.005) and h["muc_or_chemo"] == pytest.approx(0.88, abs=0.005)
    assert h["late"] == pytest.approx(-2.75) and h["obs_muc_or"] == pytest.approx(0.8586, abs=1e-4)
    assert "share_draws_ratio_above_1.30" not in set(pd.read_csv(os.path.join(OUT, "contrasts.csv")).quantity)


def test_stored_outputs_equal_a_fresh_run(tmp_path):
    import hypno_contrast as hc
    fz.main(DRAWS, str(tmp_path))
    hc.main(DRAWS, str(tmp_path))
    for name, n in (("schedules.csv", 8), ("probes.csv", 7), ("window.csv", 21), ("hypno.csv", 1), ("contrasts.csv", 26)):
        a, b = pd.read_csv(os.path.join(OUT, name)), pd.read_csv(tmp_path / name)
        assert len(a) == n
        pd.testing.assert_frame_equal(a, b, rtol=1e-9, atol=1e-9)


def test_tumor_deletion_table():
    d = pd.read_csv(os.path.join(OUT, "influence_tumor_likelihood.csv")).set_index("omitted")
    rows = pd.read_csv(os.path.join(APP, "data", "refit_trials_2026_10_25c_main.csv"))
    fam = sorted(rows.first_author.unique())
    assert list(d.index) == ["full"] + fam and len(fam) == 19
    assert d.loc["full", "arms"] == 45 and d.loc["full", "units"] == 21
    assert (d.arms[1:] == [45 - (rows.first_author == f).sum() for f in fam]).all()   # every arm of the family is removed
    assert d.loc["CAIR", "units"] == 19 and d.loc["Yamazaki", "units"] == 19 and d.loc["RTOG9003", "arms"] == 41
    mle = json.load(open(os.path.join(APP, "fit", "output_frequentist", "tumor_matched_f0e067bed39d276d", "mle.json")))
    assert d.loc["full", "loglik"] == pytest.approx(mle["ll"], abs=1e-6)
    assert d.loc["full", "d55_20"] == pytest.approx(mle["targets"]["contrast[0]"], abs=1e-5)
    assert d.loc["full", "d60_25"] == pytest.approx(mle["targets"]["contrast[3]"], abs=1e-5)
    flips = lambda c: sorted(d.index[1:][(d[c][1:] > 0) != (d.loc["full", c] > 0)])  # noqa: E731
    assert flips("d60_25") == ["CAIR", "CHART", "Ghoshal", "RTOG9003", "TROG9101", "Yamazaki"]
    assert flips("d55_20") == [] and flips("d54_18") == [] and flips("d65_30") == []
    assert flips("d57_20") == ["EORTC22791", "EORTC22851", "Jackson", "PMH_HF"]
    assert len(flips("U61_18")) == 8 and flips("U61_15") == ["EORTC22791"] and flips("d51.75_15") == []
    assert (d.starts_at_optimum >= 3).all() and (d.pgrad < 1e-3).all()
    fold = os.path.join(OUT, "folds", "CAIR.csv")
    if os.path.exists(fold):                       # regenerable intermediate, not committed
        left = set(pd.read_csv(fold).first_author)
        assert "CAIR" not in left and "CAIR_vs_CB" in left and len(left) == 18


def test_acute_deletion_table(tmp_path):
    d = pd.read_csv(os.path.join(OUT, "influence_acute.csv")).set_index("omitted")
    assert len(d) == 23 and d.index[0] == "none"
    assert d.loc["none", "or_vs_70_35"] == pytest.approx(2.3952, abs=1e-4) and d.loc["none", "r"] == pytest.approx(1.5513, abs=1e-4)
    assert d.or_vs_70_35.idxmin() == "Vienna" and d.or_vs_70_35.idxmax() == "EORTC22851"
    assert d.or_vs_70_35.min() > 2.0
    cache = os.path.join(APP, "docs", "development", "2026_11_10_early_toxicity", "step6_review", "cache")
    if not os.path.isdir(cache):
        pytest.skip("saved refits are not present in this checkout")
    import influence_acute as ia
    ia.main(APP, str(tmp_path))
    pd.testing.assert_frame_equal(d.reset_index(), pd.read_csv(tmp_path / "influence_acute.csv"), rtol=1e-9, atol=1e-9)


# ---- added 2026-12-25 (second revision): late assumptions at the decision, overall times of single trials

def test_late_limit_dose_has_the_late_effect_of_the_reference():
    for m, T in ((15, 19), (20, 26), (25, 33), (30, 40)):
        assert fz.late_limit_dose(m, T) == pytest.approx(fz.late_isoeffective_dose(m), abs=1e-9)
        for _, b, k in fz.LATE_SCENARIOS:
            D = fz.late_limit_dose(m, T, b, k)
            assert fz.late_eqd2(D, m, T, b, k) == pytest.approx(fz.late_eqd2(70.0, 35, 47, b, k), abs=1e-8)
    assert fz.late_limit_dose(25, 33, 0.85) < fz.late_limit_dose(25, 33, 2.0) < fz.late_limit_dose(25, 33)
    assert fz.late_limit_dose(25, 33, 3.0, 0.29) < fz.late_limit_dose(25, 33)


def test_window_late_table_and_fresh_run(tmp_path):
    w, l = pd.read_csv(os.path.join(OUT, "window.csv")).set_index("n"), pd.read_csv(os.path.join(OUT, "window_late.csv")).set_index("n")
    assert list(l.index) == list(w.index) and len(l) == 21
    np.testing.assert_allclose(l.W61, w.overlap_width61, atol=1e-12)
    for n, ab2, low, tim in ((30, 0.301, -0.479, -0.589), (25, 0.246, -1.284, -1.348), (20, -0.331, -2.555, -2.403)):
        assert (l.loc[n, "W_ab2"], l.loc[n, "W_low_ab"], l.loc[n, "W_time"]) == pytest.approx((ab2, low, tim), abs=2e-3)
    assert (l.W_low_ab[l.index < 35] < 0).all() and (l.W_time[l.index < 35] < 0).all()
    assert pd.isna(l.loc[30, "grid61"]) and float(l.loc[25, "grid61"]) == 62.5
    fz.main(DRAWS, str(tmp_path))
    pd.testing.assert_frame_equal(pd.read_csv(os.path.join(OUT, "window_late.csv")), pd.read_csv(tmp_path / "window_late.csv"), rtol=1e-9, atol=1e-9)


def test_window_row_refuses_another_reference(draws):
    with pytest.raises(ValueError):
        fz.window_row(25, (66.0, 33, 6), *draws)


def test_time_replacement_changes_only_the_named_trial():
    import csv
    import time_convention as tc
    rows = list(csv.DictReader(open(os.path.join(APP, "data", "refit_trials_2026_10_25c_main.csv"), encoding="utf8")))
    fams = tc.changed_families(rows)
    assert len(fams) == 18 and "Hliniak" not in fams
    total = 0
    for f in fams:
        new, idx = tc.modify(rows, f)
        assert idx and {rows[i]["first_author"] for i in idx} == {f}
        for i, (a, b) in enumerate(zip(rows, new)):
            if i in idx:
                assert float(b["total_time_days"]) == float(a["T_nominal_days"]) != float(a["total_time_days"])
            else:
                assert {k: v for k, v in a.items() if k != "total_time_days"} == {k: v for k, v in b.items() if k != "total_time_days"}
                assert float(a["total_time_days"]) == float(b["total_time_days"])
        total += len(idx)
    assert total == 38 and len(tc.modify(rows, "all_times")[1]) == 38 and tc.modify(rows, "control")[1] == []


def test_time_convention_table():
    t = pd.read_csv(os.path.join(OUT, "time_convention_likelihood.csv")).set_index("case")
    inf = pd.read_csv(os.path.join(OUT, "influence_tumor_likelihood.csv")).set_index("omitted")
    assert len(t) == 26 and t.index[0] == "control" and (t.kind == "family").sum() == 18
    for c in ("loglik", "d55_20", "d60_25", "d65_30", "U61_18"):
        assert t.loc["control", c] == pytest.approx(inf.loc["full", c], abs=1e-6)
    fam = t[t.kind == "family"]
    assert list(fam.index[(fam.d60_25 > 0) != (t.loc["control", "d60_25"] > 0)]) == ["RTOG8313"]
    assert (fam.d55_20 < 0).all() and t.loc["all_times", "d55_20"] == pytest.approx(0.118, abs=2e-3)
    assert t.loc["RTOG8313", "d60_25"] == pytest.approx(-0.117, abs=2e-3) and t.loc["EORTC22851", "d60_25"] == pytest.approx(2.176, abs=2e-3)
    assert (t.starts_at_optimum >= 3).all() and (t.pgrad < 1e-3).all()


def test_unknown_filter_names_are_refused(tmp_path, monkeypatch):
    import influence_tumor as it, time_convention as tc
    monkeypatch.setenv("TIME_CASES", "RTOG8313,no_such_trial")
    with pytest.raises(ValueError, match="no_such_trial"):
        tc.main(APP, str(tmp_path))
    monkeypatch.setenv("INFLUENCE_FAMILIES", "RTOG_8313")
    with pytest.raises(ValueError, match="RTOG_8313"):
        it.main(APP, str(tmp_path))
