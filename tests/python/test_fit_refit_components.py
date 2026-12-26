"""fit_refit.load: a file that has the fraction-component columns must give them on every row.

Before 2026-12-26 one blank total_dose_gy or sum_d2_gy2 cell switched EVERY arm to n x d and n x d^2,
which for the main data moves sum(d^2) of the Jackson twice-daily arm and of every arm with two
fraction sizes, with no message. A file with neither column (the 2018 table) still uses n x d.
"""
import csv, importlib, os, sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "fit"))
MAIN = os.path.join(ROOT, "data", "refit_trials_2026_10_25c_main.csv")


def F():
    import fit_refit
    return importlib.reload(fit_refit)


def rewrite(tmp_path, change):
    rows = list(csv.DictReader(open(MAIN, encoding="utf-8")))
    fields = list(rows[0])
    fields = change(rows, fields) or fields
    p = str(tmp_path / "d.csv")
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    return p


def test_main_file_uses_its_components():
    rows, _, d = F().load(MAIN)
    assert d["dsum"] == [float(r["total_dose_gy"]) for r in rows]
    assert d["d2sum"] == [float(r["sum_d2_gy2"]) for r in rows]
    nd2 = [float(r["n_fractions"]) * float(r["dose_per_fraction_gy"]) ** 2 for r in rows]
    assert max(abs(a - b) for a, b in zip(d["d2sum"], nd2)) > 0.5        # the fallback would not be harmless


@pytest.mark.parametrize("col,value", [("sum_d2_gy2", ""), ("total_dose_gy", ""), ("sum_d2_gy2", "nan"),
                                       ("total_dose_gy", "0"), ("sum_d2_gy2", "-3"), ("total_dose_gy", "x")])
def test_one_bad_component_cell_is_refused(tmp_path, col, value):
    p = rewrite(tmp_path, lambda rows, fields: rows[7].__setitem__(col, value))
    with pytest.raises(ValueError, match=f"line 9 .*{col}"):
        F().load(p)


def test_one_missing_component_column_is_refused(tmp_path):
    p = rewrite(tmp_path, lambda rows, fields: [c for c in fields if c != "sum_d2_gy2"])
    with pytest.raises(ValueError, match="sum_d2_gy2"):
        F().load(p)


def test_file_without_either_column_uses_n_times_d(tmp_path):
    p = rewrite(tmp_path, lambda rows, fields: [c for c in fields if c not in ("total_dose_gy", "sum_d2_gy2")])
    rows, _, d = F().load(p)
    assert d["dsum"] == [float(r["n_fractions"]) * float(r["dose_per_fraction_gy"]) for r in rows]
    assert d["d2sum"] == pytest.approx([float(r["n_fractions"]) * float(r["dose_per_fraction_gy"]) ** 2 for r in rows], rel=1e-12)
