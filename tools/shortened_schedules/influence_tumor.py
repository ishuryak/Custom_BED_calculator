#!/usr/bin/env python3
"""Trial influence on the tumor model: refit the fixed-onset model by maximum likelihood with one
trial family removed at a time (19 deletions and a full-data control).

Usage: python3 influence_tumor.py APP_DIR OUT_DIR [N_RANDOM_STARTS]
  APP_DIR  checkout of the calculator repository (fit/frequentist and the trial table)
  OUT_DIR  receives influence_tumor_likelihood.csv, the reduced trial tables (folds/) and one
           checkpoint per fit (checkpoints/). A checkpoint holds the fit, never the scores. It is reused
           only when its record is whole (digest), its identity (trial table, stored full-data fit, the
           reduced design, starts, seed, fitting code) matches the current run and its optimum is verified
           again on the current design. Scores are recomputed from the parameters at every run.
  N_RANDOM_STARTS  random starts per fit besides the deterministic and the warm start (default 15)

This is a likelihood point estimate: no prior, and the calibrated dose-dependent model is not
refitted. Every fit re-estimates the remaining baselines and all common parameters. Schedule
columns are the change in effective tumor BED (Gy) against 70 Gy / 35 fractions / 47 days.
Environment: INFLUENCE_PARALLEL=0 forces one process. INFLUENCE_FAMILIES=a,b limits the folds
(smoke test). One line is printed per finished fit.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv, hashlib, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import feasibility as fz  # noqa: E402

DATA = os.path.join("data", "refit_trials_2026_10_25c_main.csv")
FROZEN = os.path.join("fit", "output_frequentist", "tumor_matched_f0e067bed39d276d", "mle.json")
SEED = 20261225


def targets():
    """(column, total dose, fractions, days): named schedules, probes and the operative caps."""
    out = [(f"d{D:g}_{m}", D, m, int(fz.treatment_days(m, 5)[-1]))
           for D, m in ((65.0, 30), (60.0, 25), (58.0, 20), (57.0, 20), (56.0, 20), (55.0, 20), (54.0, 18), (46.5, 15))]
    for m in (30, 25, 20, 18, 15):
        T = int(fz.treatment_days(m, 5)[-1])
        out.append((f"U61_{m}", float(min(fz.late_isoeffective_dose(m), fz.fowler_limit_dose(m, T, 61.0))), m, T))
    out.append(("U59_20", float(min(fz.late_isoeffective_dose(20), fz.fowler_limit_dose(20, 26, 59.0))), 20, 26))
    out.append(("d51.75_15", 51.75, 15, 19))     # highest 0.05 Gy per fraction grid dose below U61 at 15 fractions
    return out


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def write_atomic(path, text):
    """Write a whole file under a temporary name and rename it, so a reader never sees a partial file."""
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf8", newline="") as h:     # closed before the rename (required on Windows file systems)
        h.write(text)
    for attempt in range(40):                                   # a file-sync client can hold a new file for a moment
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if attempt == 39:
                raise
            time.sleep(0.5)


def write_csv_atomic(path, rows, fields=None):
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields or list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    write_atomic(path, buf.getvalue())


def fit_identity(ml, app, design, label, n_random, seed):
    """What a stored fit must share with the current run to be reused: the data, the stored full-data fit, the
    reduced design actually fitted, the fitting code, the support, the starts and the seed. The scored
    schedules are not part of it, because scores are recomputed from the stored parameters at every run."""
    return json.loads(json.dumps(dict(data_sha256=sha(os.path.join(app, DATA)), frozen_sha256=sha(os.path.join(app, FROZEN)),
                                      design_sha256=design["design_sha256"], label=label, support="matched", n_random=n_random,
                                      seed=seed, code=ml.code_digest())))


def record_digest(identity, fit):
    return hashlib.sha256(json.dumps(dict(identity=identity, fit=fit), sort_keys=True).encode()).hexdigest()


def optimum_problem(model, fit, strict_ties):
    """None when the stored or new optimum is verified on the current design, else the reason."""
    try:
        x, th = np.array(fit["x"], float), fit["theta"]
        if not (np.isfinite(x).all() and np.isfinite(model.pack(th)).all() and np.allclose(model.pack(th), x, rtol=0, atol=1e-9)):
            return "parameters are missing, not finite or inconsistent"
        with np.errstate(all="raise"):
            ll, grad = model.loglik_grad(x, 40)
        if not (np.isfinite(grad).all() and abs(ll - fit["ll"]) < 1e-6):
            return "the log-likelihood does not reproduce"
        if not (fit["pgrad"] < 1e-3 and fit["quad_change"] < 1e-6):
            return f"not converged (pgrad {fit['pgrad']:.3g})"
        if strict_ties and not (fit["converged"] and fit["n_ties"] >= 2):
            return f"only {fit['n_ties']} start(s) reached the optimum"
    except (KeyError, TypeError, ValueError, FloatingPointError) as e:
        return f"unreadable fit record ({type(e).__name__})"
    return None


def stored_fit(ck, ident, model, strict_ties):
    """The fit of a checkpoint, only when the record is whole, belongs to this run and its optimum is verified."""
    try:
        with open(ck, encoding="utf8") as h:
            old = json.load(h)
        fit = old["fit"]
        if old.get("complete") is True and old.get("identity") == ident and old.get("digest") == record_digest(ident, fit) \
                and optimum_problem(model, fit, strict_ties) is None:
            return fit
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def save_fit(ck, ident, fit):
    fit = json.loads(json.dumps(fit, default=float))
    write_atomic(ck, json.dumps(dict(identity=ident, fit=fit, digest=record_digest(ident, fit), complete=True)))
    return fit


def score_fit(fit):
    """Parameters and the change in effective tumor BED of every current target, from the stored parameters."""
    t = fit["theta"]
    a, b, lam, g, tk = (float(t[k]) for k in ("alpha", "ab", "lam", "g", "Tk"))
    e = lambda D, n, T: D * (1 + D / (n * b)) - (lam * np.logaddexp(0, 3 * (T - tk)) / 3 + g * T) / a  # noqa: E731
    row = dict(loglik=fit["ll"], alpha=a, ab=b, lam=lam, Tk=tk, g=g, sigma=float(t["sigma"]), eqd2_per_day=(lam + g) / a / (1 + 2 / b))
    for name, D, m, T in targets():
        row[name] = float(e(D, m, T) - e(70.0, 35, 47))
    row.update(starts=fit["n_starts"], starts_at_optimum=fit["n_ties"], pgrad=fit["pgrad"],
               on_limit=",".join(x["parameter"] for x in fit["boundary"]))
    if not np.isfinite([v for v in row.values() if not isinstance(v, str)]).all():
        raise ArithmeticError("a parameter or a score is not finite")
    return row


def fit_fold(app, out, family, index, n_random):
    """Fit one fold in its own process, or reuse its verified checkpoint. Returns (row, reused). The row is always
    recomputed from the fitted parameters, so a stored score is never trusted."""
    import warnings
    sys.path.insert(0, os.path.join(app, "fit", "frequentist"))
    import fit_ml as ml
    # trial points far from the optimum overflow harmlessly; the optimum itself is rechecked with floating-point exceptions raised
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    src = os.path.join(app, DATA)
    rows = list(csv.DictReader(open(src, encoding="utf8")))
    keep = [r for r in rows if r["first_author"] != family]
    if family != "full" and len(keep) == len(rows):
        raise ValueError(f"family {family} is not in the trial table")
    fold = os.path.join(out, "folds", family + ".csv")
    write_csv_atomic(fold, keep, list(rows[0]))                 # recreated at every run, so a missing or edited copy cannot matter
    base, d = ml.D.tumor_design(src), ml.D.tumor_design(fold)
    frozen = json.load(open(os.path.join(app, FROZEN)))
    if base["design_sha256"] != frozen["design_sha256"]:
        raise ValueError("the trial table is not the one of the stored full-data fit")
    model = ml.Model("tumor", "matched", d)
    ident = fit_identity(ml, app, d, family, n_random, SEED + index)
    ck = os.path.join(out, "checkpoints", family + ".json")
    fit = stored_fit(ck, ident, model, strict_ties=False)
    reused = fit is not None
    if not reused:
        th = dict(frozen["theta"])
        th["c"] = [th["c"][base["units"].index(u)] for u in d["units"]]
        fit = ml.multistart(model, np.random.default_rng(SEED + index), n_random, extra_starts=[model.pack(th)])
        why = optimum_problem(model, fit, strict_ties=False)
        if why:
            raise ArithmeticError(f"{family}: optimum not verified, {why}")
        fit = save_fit(ck, ident, fit)
    if family == "full" and abs(fit["ll"] - frozen["ll"]) > 1e-6:
        raise ArithmeticError("the full-data control does not reproduce the stored log-likelihood")
    return dict(omitted=family, arms=len(keep), units=len(d["units"]), **score_fit(fit)), reused


def main(app, out, n_random=15):
    app, out = os.path.abspath(app), os.path.abspath(out)
    for sub in ("folds", "checkpoints"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)
    rows = list(csv.DictReader(open(os.path.join(app, DATA), encoding="utf8")))
    families = sorted({r["first_author"] for r in rows})
    if (len(families), len(rows)) != (19, 45):
        raise ValueError(f"expected 19 trial families and 45 arms, found {len(families)} and {len(rows)}")
    jobs = [("full", 0)] + [(f, i + 1) for i, f in enumerate(families)]   # seed index is stable per family
    only = [x for x in os.environ.get("INFLUENCE_FAMILIES", "").split(",") if x]
    unknown = [x for x in only if x not in families]
    if unknown:
        raise ValueError(f"unknown trial(s) in INFLUENCE_FAMILIES: {unknown}")
    if only:
        jobs = [j for j in jobs if j[0] in only or j[0] == "full"]
    workers = 1 if os.environ.get("INFLUENCE_PARALLEL") == "0" else max(1, min(8, (os.cpu_count() or 2) // 2 - 1))
    print(f"{len(jobs)} fits, {n_random} random starts each, {workers} worker(s)", flush=True)
    res, done = {}, 0
    with ProcessPoolExecutor(workers) as ex:
        fut = {ex.submit(fit_fold, app, out, f, i, n_random): f for f, i in jobs}
        for k in as_completed(fut):
            row, reused = k.result()
            res[fut[k]] = row
            done += 1
            print(f"[{done}/{len(jobs)}] {fut[k]}{' (checkpoint reused)' if reused else ''}: d60_25 {row['d60_25']:+.3f}, "
                  f"{row['starts_at_optimum']} of {row['starts']} starts at the optimum, on limit: {row['on_limit']}", flush=True)
    ordered = [res[f] for f, _ in jobs]
    # a subset (smoke test) never replaces the complete table
    if not only and [r["omitted"] for r in ordered] != ["full"] + families:
        raise ValueError("the result does not hold the fit to all trials and each trial exactly once")
    path = os.path.join(out, "influence_tumor_subset.csv" if only else "influence_tumor_likelihood.csv")
    write_csv_atomic(path, ordered)
    print("written", path)


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:]))
