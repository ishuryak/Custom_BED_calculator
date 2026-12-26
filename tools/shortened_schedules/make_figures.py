"""Figures 1-3 of the manuscript.

Usage: python3 make_figures.py REPO_DIR WINDOW_CSV OUT_DIR [STYLE_FILE]
REPO_DIR is a checkout of the calculator repository (for the stored likelihood
profiles and the comparison record). WINDOW_CSV is written by feasibility.py.
"""
import sys, os, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy import stats

BLUE, ORANGE, GREEN, VERM = "#0072B2", "#E69F00", "#009E73", "#D55E00"

def fig_design(out):
    fig, ax = plt.subplots(figsize=(15, 9.4))
    ax.set_xlim(0, 15); ax.set_ylim(0, 9.4); ax.axis("off")
    def box(x, y, w, h, text, fc):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                    fc=fc, ec="black", lw=1.8))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=13.5, fontweight="bold")
    def arrow(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=2.2, color="black"))
    W, H = 4.3, 1.95
    xs = [0.2, 5.35, 10.5]
    y1, y2, y3 = 7.25, 4.2, 0.35
    box(xs[0], y1, W, H, "Tumor control\n19 randomized trials\n(21 fitting units), 45 arms,\n8,279 patients, no\nconcurrent chemotherapy", "#DCEBF7")
    box(xs[1], y1, W, H, "Severe acute mucositis\n22 randomized trials,\n51 arms,\n6,042 patients", "#DCEBF7")
    box(xs[2], y1, W, H, "Late effects\nNot fitted to trials:\nassumed α/β of 3 Gy\n(2 to 4.5 Gy),\nno time factor", "#DCEBF7")
    box(xs[0], y2, W, H, "Two tumor models\nLinear-quadratic dose\nminus repopulation with\nfixed onset or dose-\ndependent onset", "#FBEBCB")
    box(xs[1], y2, W, H, "Acute tolerance model\nPublished zone (59 to 61 Gy)\nsets the acute dose limit.\nMucositis fit: reported\nas a separate signal", "#FBEBCB")
    box(xs[2], y2, W, H, "Late model\nLinear-quadratic dose\nin 2-Gy equivalents,\ntwo sensitivity scenarios", "#FBEBCB")
    box(xs[0], y3, W, H, "Named shorter schedules\nscored on three endpoints\nagainst 70 Gy in 35\nfractions over 47 days", "#D9F0E6")
    box(xs[1], y3, W, H, "Dose limits for 15 to 35\nfractions: tumor-equivalent\ndose against the late\nand acute limits", "#D9F0E6")
    box(xs[2], y3, W, H, "Checks\nRemoval of single trials,\noverall times used in fitting,\nHYPNO compared with\nprimary fits", "#D9F0E6")
    for x in xs:
        arrow(x + W / 2, y1 - 0.06, x + W / 2, y2 + H + 0.06)
    ym = (y2 + y3 + H) / 2
    ax.plot([xs[0] + W / 2, xs[2] + W / 2], [ym, ym], color="black", lw=2.2)
    for x in xs:
        ax.plot([x + W / 2, x + W / 2], [y2 - 0.04, ym], color="black", lw=2.2)
        arrow(x + W / 2, ym, x + W / 2, y3 + H + 0.06)
    p = os.path.join(out, "Figure1_design.png"); fig.savefig(p, dpi=600, bbox_inches="tight"); plt.close(fig); return p

def lam_plus_g_prior(x):
    """Exact prior density of lambda + g: lognormal (median 0.1, log standard deviation 1.5) plus an independent
    uniform on 0.0046 to 0.021, which is the difference of two lognormal distribution functions over the width."""
    F = stats.lognorm(s=1.5, scale=0.1).cdf
    return (F(np.asarray(x, float) - 0.0046) - F(np.asarray(x, float) - 0.021)) / (0.021 - 0.0046)


def fig_profiles(repo, out):
    gdir = os.path.join(repo, "fit", "output_frequentist", "tumor_matched_f0e067bed39d276d", "profiles")
    comp = json.load(open(os.path.join(repo, "fit", "output_frequentist", "comparison", "comparison.json")))["models"]["tumor_matched"]
    post = {r["target"]: r["posterior"] for r in comp["rows"]}
    panels = [("ab", "Tumor α/β (Gy)", True, stats.lognorm(0.354, scale=10).pdf),
              ("Tk", "Repopulation onset $T_k$ (days)", False, stats.truncnorm(-2.8, 3.2, loc=28, scale=10).pdf),
              ("g", "Background growth $g$ (per day)", False, stats.uniform(0.0046, 0.021 - 0.0046).pdf),
              ("lam_plus_g", "λ + $g$ (per day)", False, lam_plus_g_prior)]
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.6))
    for ax, (t, label, logx, pdf), tag in zip(axes.flat, panels, "ABCD"):
        d = json.load(open(os.path.join(gdir, t + ".json")))
        c = np.array([r[:2] for r in d["curve"]], float); c = c[np.argsort(c[:, 0])]
        if logx: c = c[c[:, 0] > 0]
        ax.plot(c[:, 0], c[:, 1] - d["ll_hat"], "-o", color=BLUE, ms=3.5, lw=2.2, label="Profile log-likelihood")
        ax.axhline(-1.92, color="black", ls="--", lw=1.3, label="95% cutoff (−1.92)")
        lo, med, hi = post[t]
        ax.axvspan(lo, hi, color=ORANGE, alpha=0.25, label="Posterior 95% interval and median")
        ax.axvline(med, color=ORANGE, lw=2.2)
        xs = np.geomspace(c[:, 0].min(), c[:, 0].max(), 600) if logx else np.linspace(c[:, 0].min(), c[:, 0].max(), 600)
        dens = pdf(xs)
        ax.plot(xs, -8 + 8 * dens / dens.max(), color=GREEN, lw=2.2, label="Prior density (rescaled)")
        ax.set_ylim(-8, 0.6)
        if logx: ax.set_xscale("log")
        else: ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        ax.set_xlabel(label); ax.set_ylabel("Log-likelihood drop")
        ax.text(-0.17, 1.02, tag, transform=ax.transAxes, fontsize=20, fontweight="bold")
    h, l = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, frameon=False, fontsize=14)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    p = os.path.join(out, "Figure2_profiles.png"); fig.savefig(p, dpi=600, bbox_inches="tight"); plt.close(fig); return p

def fig_window(window_csv, out):
    w = pd.read_csv(window_csv).sort_values("n")
    pts = [(30, 65.0, "65 Gy / 30 fx", (12, -6)), (30, 60.0, "60 Gy / 30 fx", (12, -6)), (25, 60.0, "60 Gy / 25 fx", (7, -16)),
           (20, 55.0, "55 Gy / 20 fx", (7, -16)), (18, 54.0, "54 Gy / 18 fx", (-8, -24)), (15, 46.5, "46.5 Gy / 15 fx", (12, -4))]
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 7.4), sharey=True)
    for ax, tag, title, letter in zip(axes, ("di", "dd"), ("Fixed repopulation onset", "Dose-dependent repopulation onset"), "AB"):
        ax.fill_between(w["n"], w["D_acute59"], w["D_acute61"], color=VERM, alpha=0.35, lw=0,
                        label="Acute tolerance zone, 59 to 61 Gy (assumed)")
        ax.fill_between(w["n"], w["D_late_ab2"], w["D_late_ab45"], color="0.6", alpha=0.45, lw=0,
                        label="Same late effect, α/β 2 to 4.5 Gy (assumed)")
        ax.plot(w["n"], w["D"], color="black", lw=2.6, label="Same late effect, α/β 3 Gy")
        ax.fill_between(w["n"], w[f"D_tumor_{tag}_lo"], w[f"D_tumor_{tag}_hi"], color=BLUE, alpha=0.25, lw=0,
                        label="Same tumor effect, 95% interval")
        ax.plot(w["n"], w[f"D_tumor_{tag}"], color=BLUE, lw=2.6, marker="o", ms=4.5, label="Same tumor effect, median")
        ax.plot(w["n"], w["U61"], color="#CC0000", lw=2.2, ls="--", marker="s", ms=4, label="Upper dose limit")
        big = w.loc[(w["n"] < 35) & (w["U61"] / w["n"] > 2.55), "n"]       # upper limit above the largest fitted fraction size
        ax.axvline(big.max() + 0.5, color="0.3", ls=":", lw=1.8)
        for n, D, lab, off in pts:
            ax.plot(n, D, "o", ms=9, mfc="white", mec="black", mew=2.2, zorder=5)
            ax.annotate(lab, (n, D), xytext=off, textcoords="offset points", fontsize=12.5, fontweight="bold", va="center")
        ax.set_xlim(14.5, 35.5); ax.set_ylim(44, 76)
        ax.set_xticks([15, 20, 25, 30, 35])
        ax.set_xticklabels(["15\n(19 d)", "20\n(26 d)", "25\n(33 d)", "30\n(40 d)", "35\n(47 d)"])
        ax.set_xlabel("Number of fractions (overall time)")
        ax.set_title(title, fontweight="bold", fontsize=16)
        ax.text(-0.02, 1.03, letter, transform=ax.transAxes, fontsize=20, fontweight="bold", ha="right", va="bottom")
    axes[0].set_ylabel("Total dose (Gy)")
    h, lab = axes[1].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.11, 1, 1))
    fig.legend(h, lab, loc="lower center", ncol=3, fontsize=13, frameon=False)
    p = os.path.join(out, "Figure3_window.png"); fig.savefig(p, dpi=600, bbox_inches="tight"); plt.close(fig); return p


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    repo, csv, out = sys.argv[1:4]
    plt.style.use(sys.argv[4] if len(sys.argv) > 4 else "default")
    os.makedirs(out, exist_ok=True)
    print(fig_design(out)); print(fig_profiles(repo, out)); print(fig_window(csv, out))
