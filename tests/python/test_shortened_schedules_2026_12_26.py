"""Code checks added with the review of 2026-12-26 of the shortened-schedules analysis: the exact prior of
λ + g drawn in the profile figure, refusal of incomplete posterior archives in the comparison of overall times,
and likelihood checkpoints that are verified and never trusted. The same tests run in the manuscript repository.
Run: python3 -m pytest tests/python/test_shortened_schedules_2026_12_26.py -q"""
import csv, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd, pytest

APP = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ANALYSIS = os.path.join(APP, "tools", "shortened_schedules")
sys.path.insert(0, ANALYSIS)
import clock_sensitivity as cs


# ---- Figure 2D

def test_prior_of_lambda_plus_g_is_the_exact_density():
    import make_figures as mf
    xs = np.linspace(0.0046, 60, 2_000_001)
    d = mf.lam_plus_g_prior(xs)
    assert np.trapezoid(d, xs) == pytest.approx(1.0, abs=2e-3) and (d >= 0).all()
    fine = np.linspace(0.005, 0.2, 200001)
    f = mf.lam_plus_g_prior(fine)
    assert fine[f.argmax()] == pytest.approx(0.0262, abs=5e-4)
    assert float(mf.lam_plus_g_prior(0.00846265) / f.max()) == pytest.approx(0.11644, abs=2e-4)
    assert mf.lam_plus_g_prior(0.0046) == 0
    src = open(os.path.join(ANALYSIS, "make_figures.py"), encoding="utf8").read()
    assert "gaussian_kde" not in src and "default_rng" not in src


# ---- the comparison of overall times refuses an incomplete archive

def archive(tmp_path, damage=None, n=5):
    """A synthetic archive in which every conditional sample is calibrated exactly to its fixed-onset sample."""
    root = tmp_path / "arch"
    sub = root / "fit" / "output_refit_2026_10_25c_main"
    kid = sub / f"dd_calibrated_onset7_n{n}"
    os.makedirs(kid), os.makedirs(sub / "di_primary")
    a, b, g, lam, tk = 0.1, 10.0, 0.01, 0.1, 20.0
    par = pd.DataFrame(dict(chain__=np.repeat([1, 2, 3, 4], 2000), iter__=np.tile(np.arange(2000), 4), alpha=a, ab=b, g=g, **{"lambda": lam}, Tk=tk))
    par.to_csv(sub / "di_primary" / "draws_params.csv", index=False)
    sha = hashlib.sha256(open(sub / "di_primary" / "draws_params.csv", "rb").read()).hexdigest()
    json.dump(dict(parent_di_draws_sha256=sha), open(kid / "identity.json", "w"))
    json.dump(dict(n_pooled=4 * n), open(kid / "summary.json", "w"))
    for z in np.rint(np.linspace(0, 7999, n)).astype(int):
        q = pd.DataFrame(dict(di_draw=z, chain=[1, 2, 3, 4], iter=[5, 5, 5, 5], gate_pass=True, divergent=0, alpha=a, ab=b, g=g, **{"lambda": lam},
                              Tk=tk, lambda_dd=lam / (1 - np.exp(-a * 84 / 47)), c_over_alpha=84 * tk / 47, max_rhat=1.0, min_ess_bulk=900.0,
                              min_ess_tail=900.0))
        if damage and z == 2000:
            q = damage(q)
        q.to_csv(kid / f"di_draw_{z:05}.csv", index=False)
    return str(root)


def nan_rate(q):
    q.loc[1, "lambda_dd"] = np.nan
    return q


def no_gate_flag(q):
    q["gate_pass"] = q.gate_pass.astype(object)
    q.loc[2, "gate_pass"] = np.nan
    return q


def repeated_sample(q):
    q.loc[3, ["chain", "iter"]] = q.loc[0, ["chain", "iter"]].to_numpy()
    return q


def test_synthetic_archive_is_scored_with_equal_weight_per_parent(tmp_path):
    a = archive(tmp_path)
    rows = cs.one(a, a, "main", 5)
    assert len(rows) == len(cs.keys()) and all(np.isfinite([r["di_all_pct"], r["dd_pct"], r["both_pct"]]).all() for r in rows)
    assert all(r["both_pct"] <= min(r["di_parents_pct"], r["dd_pct"]) + 1e-9 for r in rows)


@pytest.mark.parametrize("damage,word", [(nan_rate, "non-finite"), (no_gate_flag, "gate flag"), (repeated_sample, "repeated chain and iteration"),
                                         (lambda q: q.iloc[0:0], "no conditional samples")])
def test_incomplete_archives_are_refused(tmp_path, damage, word):
    a = archive(tmp_path, damage)
    with pytest.raises(ValueError, match=word):
        cs.one(a, a, "main", 5)


# ---- checkpoints of the likelihood refits are verified, never trusted

def fit(script, out, env):
    e = dict(os.environ, INFLUENCE_PARALLEL="0", **env)
    r = subprocess.run([sys.executable, os.path.join(ANALYSIS, script), APP, str(out), "1"], capture_output=True, text=True, env=e)
    assert r.returncode == 0, r.stderr[-800:]
    return r.stdout


@pytest.mark.parametrize("script,env,sub,ckdir,copies,unit,key", [
    ("influence_tumor.py", dict(INFLUENCE_FAMILIES="Hliniak"), "influence_tumor_subset.csv", "checkpoints", "folds", "Hliniak", "omitted"),
    ("time_convention.py", dict(TIME_CASES="RTOG8313"), "time_convention_subset.csv", "time_checkpoints", "time_variants", "RTOG8313", "case"),
])
def test_checkpoints_are_verified_before_reuse(tmp_path, script, env, sub, ckdir, copies, unit, key):
    first = fit(script, tmp_path, env)
    assert "(checkpoint reused)" not in first
    ref = pd.read_csv(tmp_path / sub)
    ck = tmp_path / ckdir / f"{unit}.json"
    good = ck.read_text(encoding="utf8")

    def again():
        return fit(script, tmp_path, env), pd.read_csv(tmp_path / sub)

    out, t = again()                                                     # an intact record is reused and gives the same row
    assert f"{unit} (checkpoint reused)" in out
    pd.testing.assert_frame_equal(t, ref)

    old = json.loads(good)                                               # a stored score is never read
    old.setdefault("row", {}).update(d60_25=999.0, d55_20=999.0)
    ck.write_text(json.dumps(old), encoding="utf8")
    os.remove(tmp_path / copies / f"{unit}.csv")                         # and the reduced table is made again
    out, t = again()
    assert float(t.set_index(key).loc[unit, "d60_25"]) == pytest.approx(float(ref.set_index(key).loc[unit, "d60_25"]), abs=1e-9)
    assert os.path.exists(tmp_path / copies / f"{unit}.csv")

    old = json.loads(good)                                               # damaged parameters with the old digest: refit
    old["fit"]["theta"]["alpha"] *= 2
    ck.write_text(json.dumps(old), encoding="utf8")
    out, t = again()
    assert f"{unit} (checkpoint reused)" not in out
    pd.testing.assert_frame_equal(t, ref, check_exact=False, atol=1e-6)

    old = json.loads(good)                                               # a field that only the digest protects: refit
    old["fit"]["boundary"], old["fit"]["n_starts"] = [], 99
    ck.write_text(json.dumps(old), encoding="utf8")
    out, t = again()
    assert f"{unit} (checkpoint reused)" not in out
    pd.testing.assert_frame_equal(t, ref, check_exact=False, atol=1e-6)

    old = json.loads(good)                                               # damaged parameters with a matching digest: refit
    old["fit"]["theta"]["alpha"] *= 2
    sys.path.insert(0, ANALYSIS)
    import influence_tumor as it
    old["digest"] = it.record_digest(old["identity"], old["fit"])
    ck.write_text(json.dumps(old), encoding="utf8")
    out, t = again()
    assert f"{unit} (checkpoint reused)" not in out
    pd.testing.assert_frame_equal(t, ref, check_exact=False, atol=1e-6)

    ck.write_text(good[:len(good) // 2], encoding="utf8")                # a truncated record and a stale temporary file: refit
    (tmp_path / ckdir / f"{unit}.json.tmp").write_text("{", encoding="utf8")
    out, t = again()
    assert f"{unit} (checkpoint reused)" not in out
    pd.testing.assert_frame_equal(t, ref, check_exact=False, atol=1e-6)

    old = json.loads(ck.read_text(encoding="utf8"))                      # a record of another run (other starts): refit
    old["identity"]["n_random"] = 15
    ck.write_text(json.dumps(old), encoding="utf8")
    out, _ = again()
    assert f"{unit} (checkpoint reused)" not in out


def test_complete_tables_are_not_replaced_by_a_subset(tmp_path):
    fit("influence_tumor.py", tmp_path, dict(INFLUENCE_FAMILIES="Hliniak"))
    assert not os.path.exists(tmp_path / "influence_tumor_likelihood.csv")
    rows = list(csv.DictReader(open(tmp_path / "influence_tumor_subset.csv", encoding="utf8")))
    assert [r["omitted"] for r in rows] == ["full", "Hliniak"]
