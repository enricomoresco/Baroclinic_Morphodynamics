"""Fig. 6 of the paper: the coefficient gamma = lim (F - 1)/delta for the closures tested (Appendix D).

Values, all from stored results:
- eddy viscosity of fixed shape, linear and parabolic: Eq. (8), verification/equilibrium_model.closure;
- mixing length: results/kepsilon_closures.json (analytic);
- 1DV k-epsilon, neutral and stratified (c3 = -0.4 and -0.6): (F - 1)/delta at delta = -0.005,
  results/kepsilon_sweep.json;
- 1DV k-epsilon with the nudging of the ROMS runs (86 s): results/kepsilon_nudging.json (delta = -0.02);
- ROMS: local deficit on the bed with only the cumulative correction at eps = 0.1,
  results/roms_equilibrium.json.
Writes figures/fig_gamma.(pdf|png).
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results"
sys.path.insert(0, str(REPO / "verification"))
from equilibrium_model import closure                                    # noqa: E402

D0, Z0 = 10.0, 0.001
HIGH_END = 0.3                                                           # value used in Sec. V


def values():
    lam = np.log(D0 / Z0)
    clo = json.loads((RES / "kepsilon_closures.json").read_text())
    sweep = json.loads((RES / "kepsilon_sweep.json").read_text())["cases"]
    nud = json.loads((RES / "kepsilon_nudging.json").read_text())
    roms = json.loads((RES / "roms_equilibrium.json").read_text())
    g = lambda case: (sweep[case][0]["F"] - 1.0) / sweep[case][0]["delta"]        # delta = -0.005
    gn = [r["gamma_eff"] for r in nud["runs"] if r["tau_n"] == 86.0][0]
    # (label, gamma, range or None, group: 0 without, 1 with stratification)
    return [("theory,\nparabolic", closure(lam, "parabolic")["gamma"], None, 0),
            ("theory,\nlinear", closure(lam, "linear")["gamma"], None, 0),
            ("mixing\nlength", clo["analytic"]["mixing_length"], None, 0),
            (r"$k$–$\varepsilon$", g("neutral"), None, 0),
            (r"$k$–$\varepsilon$," + "\nnudged", gn, None, 1),
            ("ROMS,\nnudged", roms["eps"]["0.1"]["gamma_local"], None, 1),
            (r"$k$–$\varepsilon$," + "\nstraining", None, (g("stratified"), g("stratified, c3=-0.6")), 1)]


def main():
    rows = values()
    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    blue, red, ink, grid = "#2f6db3", "#b2182b", "0.15", "0.9"
    x = np.array([0, 1, 2, 3, 4.6, 5.6, 6.6])                         # gap between the two groups
    fig, ax = plt.subplots(figsize=(13.9 * cm, 7.4 * cm))
    for yy in (0.1, 0.2):
        ax.axhline(yy, color=grid, lw=0.6, zorder=0)
    for (lab, val, rng, grp), xx in zip(rows, x):
        c = blue if grp == 0 else red
        if rng is None:
            ax.bar(xx, val, width=0.66, color=c, zorder=2)
            txt = f"{val:.3f}" if val < 0.01 else f"{val:.2f}"
            top = val
        else:
            mid = 0.5 * (rng[0] + rng[1])
            ax.bar(xx, mid, width=0.66, color=c, zorder=2)
            ax.plot([xx, xx], rng, color=ink, lw=0.9, zorder=3)
            ax.plot([xx - 0.1, xx + 0.1], [rng[0]] * 2, color=ink, lw=0.9, zorder=3)
            ax.plot([xx - 0.1, xx + 0.1], [rng[1]] * 2, color=ink, lw=0.9, zorder=3)
            txt, top = f"{rng[0]:.2f}–{rng[1]:.2f}", rng[1]
        ax.text(xx, top + 0.006, txt, ha="center", va="bottom", color=ink)
    ax.axhline(HIGH_END, color=ink, lw=0.8, ls="--", zorder=1)
    ax.text(x[0] - 0.4, HIGH_END + 0.006, "high-end value used in Sec. V", ha="left", va="bottom", color=ink)
    # what moves gamma within each group, below the bar labels
    for xs, head, trend in [(x[:4], "Without stratification", r"$\gamma$ falls as the turbulence adapts"),
                            (x[4:], "With stratification", r"$\gamma$ grows with the stratification")]:
        ax.annotate(head, xy=(xs.mean(), 0), xycoords=("data", "axes fraction"), xytext=(0, -38),
                    textcoords="offset points", ha="center", va="top", color=ink, fontweight="bold")
        ax.annotate(trend, xy=(xs.mean(), 0), xycoords=("data", "axes fraction"), xytext=(0, -49),
                    textcoords="offset points", ha="center", va="top", color=ink)
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] for r in rows])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(x[0] - 0.6, x[-1] + 0.6)
    ax.set_ylim(0, 0.34)
    ax.set_yticks([0, 0.1, 0.2, 0.3])
    ax.set_ylabel(r"$\gamma$")
    # right axis: what gamma means for the bed, local shoaling (5/11) gamma |delta| at |delta| = 0.1
    k = 100 * 5 / 11 * 0.1
    right = ax.secondary_yaxis("right", functions=(lambda g: k * g, lambda d: d / k))
    right.set_yticks([0, 0.5, 1.0, 1.5])
    right.set_ylabel("local shoaling (% of depth)\n" + r"at $|\delta|=0.1$")
    fig.tight_layout(pad=0.3)
    out = REPO / "figures"
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig_gamma.{ext}", dpi=300, metadata={"CreationDate": None} if ext == "pdf" else {})
    print("gamma: " + ", ".join(lab.replace("\n", " ").replace("$", "") + " " +
                                (f"{v:.3f}" if r is None else f"{r[0]:.3f}-{r[1]:.3f}") for lab, v, r, _ in rows))
    print("written: figures/fig_gamma.pdf/.png")


if __name__ == "__main__":
    main()
