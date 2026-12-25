#!/usr/bin/env python3
"""Influence of the overall times used in fitting, one trial at a time: refit the fixed-onset tumor
model by maximum likelihood after replacing the source-based overall times of ONE trial family by its
standardized nominal times (18 families have at least one arm that changes), and after four grouped
replacements and four alternative exposure assumptions for single arms.

Usage: python3 time_convention.py APP_DIR OUT_DIR [N_RANDOM_STARTS]
  APP_DIR  checkout of the calculator repository (fit/frequentist and the trial table)
  OUT_DIR  receives time_convention_likelihood.csv, the modified trial tables (time_variants/) and
           one checkpoint per fit (time_checkpoints/). A checkpoint is reused only when its identity
           (trial table, stored full-data fit, variant, starts, seed, fitting code, this script and
           the scored schedules) matches the current run.
  N_RANDOM_STARTS  random starts per fit besides the deterministic and the warm start (default 15,
           the policy of influence_tumor.py)

Patient numbers, outcomes, fitting units and the scored schedules (with their own calendars) are the
same in every fit: only the overall time, or the dose of one arm, of the fitted trials changes. This
is a different question from removing a trial (influence_tumor.py), and the two shifts do not add.
Likelihood point estimates: no prior, and the calibrated dose-dependent model is not refitted.
Environment: INFLUENCE_PARALLEL=0 forces one process. TIME_CASES=a,b limits the variants (smoke
test; the result then goes to time_convention_subset.csv). One line is printed per finished fit.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import influence_tumor as it  # noqa: E402

SEED = 20261226
GROUPS = ("delivered_times", "planned_or_derived_times", "all_times")
EXPOSURES = ("jackson_weighted", "eortc22811_42_fractions", "eortc22811_45_fractions", "ghoshal_alternative_times")


def changed_families(rows):
    return sorted({r["first_author"] for r in rows if float(r["T_nominal_days"]) != float(r["total_time_days"])})


def cases(rows):
    """(case, kind): the control, one case per family whose times change, three groups, four exposure variants."""
    return ([("control", "control")] + [(f, "family") for f in changed_families(rows)] +
            [(g, "group") for g in GROUPS] + [(e, "exposure") for e in EXPOSURES])


def modify(rows, case):
    """A copy of the trial table with the variant applied. Returns (rows, indices of changed rows)."""
    out = [dict(r) for r in rows]
    for r in out:
        fam, arm = r["first_author"], r["arm"]
        delivered = "delivered" in r["T_source_rule"]
        if (case == fam or case == "all_times" or (case == "delivered_times" and delivered)
                or (case == "planned_or_derived_times" and not delivered)):
            r["total_time_days"] = r["T_nominal_days"]
        if case == "jackson_weighted" and fam == "Jackson" and arm.startswith("Twice"):
            # 31 of 41 patients received 66 Gy in 33 fractions of 2 Gy, the last 10 received 62.8 Gy
            r.update(total_dose_gy=(31 * 66 + 10 * 62.8) / 41, sum_d2_gy2=(31 * 132 + 10 * 119.84) / 41)
        if case in ("eortc22811_42_fractions", "eortc22811_45_fractions") and fam == "EORTC22811" and arm.startswith("MFD"):
            n = 42 if "42" in case else 45
            r.update(n_fractions=n, total_dose_gy=1.6 * n, sum_d2_gy2=2.56 * n)
        if case == "ghoshal_alternative_times" and fam == "Ghoshal":
            r["total_time_days"] = 37.92 if "boost" in arm else 47.78
    idx = [i for i, (a, b) in enumerate(zip(rows, out))
           if any(float(a[k]) != float(b[k]) for k in ("total_time_days", "total_dose_gy", "sum_d2_gy2", "n_fractions"))]
    return out, idx


def fit_case(app, out, case, kind, index, n_random):
    """Fit one variant in its own process and write its checkpoint. Returns (row, reused)."""
    import warnings
    sys.path.insert(0, os.path.join(app, "fit", "frequentist"))
    import fit_ml as ml
    warnings.filterwarnings("ignore", category=RuntimeWarning)   # far trial points overflow; the optimum is rechecked below
    src, frozen_path = os.path.join(app, it.DATA), os.path.join(app, it.FROZEN)
    ident = dict(data_sha256=it.sha(src), frozen_sha256=it.sha(frozen_path), case=case, n_random=n_random, seed=SEED + index,
                 code=ml.code_digest(), script=it.sha(os.path.abspath(__file__)), targets=[list(t) for t in it.targets()])
    ck = os.path.join(out, "time_checkpoints", case + ".json")
    if os.path.exists(ck):
        with open(ck) as h:
            old = json.load(h)
        if old.get("identity") == json.loads(json.dumps(ident)) and old.get("complete"):
            return old["row"], True
    rows = list(csv.DictReader(open(src, encoding="utf8")))
    new, idx = modify(rows, case)
    if kind == "family" and not (idx and all(rows[i]["first_author"] == case for i in idx)):
        raise ValueError(f"{case}: the replacement did not change exactly the arms of that trial")
    if kind == "control" and idx:
        raise ValueError("the control changed the trial table")
    path = os.path.join(out, "time_variants", case + ".csv")
    with open(path, "w", encoding="utf8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(new)
    base, d = ml.D.tumor_design(src), ml.D.tumor_design(path)
    frozen = json.load(open(frozen_path))
    if base["design_sha256"] != frozen["design_sha256"]:
        raise ValueError("the trial table is not the one of the stored full-data fit")
    for key in ("npat", "y", "unit"):                           # only exposures may differ from the main table
        np.testing.assert_array_equal(d[key], base[key])
    moved = np.flatnonzero((base["T"] != d["T"]) | (base["dsum"] != d["dsum"]) | (base["d2sum"] != d["d2sum"]))
    if sorted(moved.tolist()) != sorted(idx):
        raise ValueError(f"{case}: the design changed in other arms than the trial table")
    model = ml.Model("tumor", "matched", d)
    fit = ml.multistart(model, np.random.default_rng(SEED + index), n_random, extra_starts=[model.pack(frozen["theta"])])
    with np.errstate(all="raise"):
        ll, grad = model.loglik_grad(np.array(fit["x"]), 40)
    if not (fit["converged"] and fit["n_ties"] >= 2 and fit["pgrad"] < 1e-3 and fit["quad_change"] < 1e-6
            and np.isfinite(grad).all() and abs(ll - fit["ll"]) < 1e-6):
        raise ArithmeticError(f"{case}: optimum not verified (pgrad {fit['pgrad']:.3g}, {fit['n_ties']} tied starts)")
    if case == "control" and abs(fit["ll"] - frozen["ll"]) > 1e-6:
        raise ArithmeticError("the control does not reproduce the stored log-likelihood")
    t = fit["theta"]
    a, b, lam, g, tk = t["alpha"], t["ab"], t["lam"], t["g"], t["Tk"]
    e = lambda D, n, T: D * (1 + D / (n * b)) - (lam * np.logaddexp(0, 3 * (T - tk)) / 3 + g * T) / a  # noqa: E731
    row = dict(case=case, kind=kind, arms_changed=len(idx), loglik=fit["ll"], alpha=a, ab=b, lam=lam, Tk=tk, g=g,
               sigma=t["sigma"], eqd2_per_day=(lam + g) / a / (1 + 2 / b))
    for name, D, m, T in it.targets():
        row[name] = float(e(D, m, T) - e(70.0, 35, 47))
    row.update(starts=fit["n_starts"], starts_at_optimum=fit["n_ties"], pgrad=fit["pgrad"],
               on_limit=",".join(x["parameter"] for x in fit["boundary"]))
    tmp = ck + ".tmp"
    with open(tmp, "w") as h:
        json.dump(dict(identity=ident, row=row, fit=fit, complete=True), h, default=float)
    for attempt in range(40):                                   # a file-sync client can hold a new file for a moment
        try:
            os.replace(tmp, ck)
            break
        except PermissionError:
            if attempt == 39:
                raise
            time.sleep(0.5)
    return row, False


def main(app, out, n_random=15):
    app, out = os.path.abspath(app), os.path.abspath(out)
    for sub in ("time_variants", "time_checkpoints"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    rows = list(csv.DictReader(open(os.path.join(app, it.DATA), encoding="utf8")))
    allc = cases(rows)
    if len(changed_families(rows)) != 18 or len(allc) != 26:
        raise ValueError(f"expected 18 trials with changed times and 26 variants, found {len(changed_families(rows))} and {len(allc)}")
    jobs = [(c, k, i) for i, (c, k) in enumerate(allc)]          # the seed index is stable per variant
    only = [x for x in os.environ.get("TIME_CASES", "").split(",") if x]
    unknown = [x for x in only if x not in {c for c, _ in allc}]
    if unknown:
        raise ValueError(f"unknown variant(s) in TIME_CASES: {unknown}")
    if only:
        jobs = [j for j in jobs if j[0] in only or j[0] == "control"]
    workers = 1 if os.environ.get("INFLUENCE_PARALLEL") == "0" else max(1, min(8, (os.cpu_count() or 2) // 2 - 1))
    print(f"{len(jobs)} fits, {n_random} random starts each, {workers} worker(s)", flush=True)
    res, done = {}, 0
    with ProcessPoolExecutor(workers) as ex:
        fut = {ex.submit(fit_case, app, out, c, k, i, n_random): c for c, k, i in jobs}
        for f in as_completed(fut):
            row, reused = f.result()
            res[fut[f]] = row
            done += 1
            print(f"[{done}/{len(jobs)}] {fut[f]}{' (checkpoint reused)' if reused else ''}: {row['arms_changed']} arm(s), d60_25 "
                  f"{row['d60_25']:+.3f}, {row['starts_at_optimum']} of {row['starts']} starts at the optimum, on limit: {row['on_limit']}",
                  flush=True)
    ordered = [res[c] for c, _, _ in jobs]
    if not only and [r["case"] for r in ordered] != [c for c, _ in allc]:
        raise ValueError("the result does not hold exactly the expected variants")
    path = os.path.join(out, "time_convention_subset.csv" if only else "time_convention_likelihood.csv")
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(ordered[0]))
        w.writeheader()
        w.writerows(ordered)
    os.replace(tmp, path)
    print("written", path)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:]))
