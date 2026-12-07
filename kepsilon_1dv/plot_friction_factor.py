"""Fig. 3 of the paper: friction factor F(delta).

Eq. (7) with linear and parabolic eddy viscosity, the 1DV k-epsilon model without and with
stratification and the linear law with the ROMS value of gamma. The shaded band marks the stratified runs without steady state; the top axis gives the horizontal
Richardson number Ri_x = 2|delta|/(1 + delta).
Reads results/kepsilon_sweep.json (run_sweep.py), results/kepsilon_threshold.json and, if present,
results/roms_equilibrium.json (roms/scripts/analyse.py).
Writes figures/fig2_friction_factor.(pdf|png).
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
LAMBDA = np.log(10.0 / 1e-3)                     # D = 10 m, z0 = 1 mm
ALPHA = {"linear": (LAMBDA - 11 / 6) / (LAMBDA - 1.5), "parabolic": (LAMBDA - 1.5) / (LAMBDA - 1.0)}


def F_analytical(delta, alpha):
    return (1 + delta) ** 2 / (1 + alpha * delta) ** 2


def main():
    sw = json.loads((ROOT / "results" / "kepsilon_sweep.json").read_text())
    roms_file = ROOT / "results" / "roms_equilibrium.json"
    g_roms = json.loads(roms_file.read_text())["eps"]["0.1"]["gamma_local"] if roms_file.exists() else 0.074
    d_max = sw["runaway_threshold"]["last_steady"]
    # refined threshold runs: steady branch close to the limit and first run without steady state
    th = json.loads((ROOT / "results" / "kepsilon_threshold.json").read_text())["runs"]
    extra = [(r["delta"], r["F_6e5"]) for r in th if r["steady"]]
    d_run = max(r["delta"] for r in th if not r["steady"])

    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "lines.linewidth": 1.4, "pdf.fonttype": 42})
    blue, orange, grey, dark = "#1d4e89", "#c2410c", "0.55", "0.15"
    fig, a = plt.subplots(figsize=(10.0 * cm, 7.2 * cm))

    a.axvspan(-0.36, d_run, color="0.92", lw=0)
    a.text(d_run - 0.013, 0.855, "no steady state", rotation=90, ha="center", va="center", color=dark, fontsize=7)
    dd = np.linspace(d_run, 0, 200)
    a.plot(dd, F_analytical(dd, ALPHA["linear"]), color=grey, lw=1.4, label="analytical, linear viscosity")
    a.plot(dd, F_analytical(dd, ALPHA["parabolic"]), "-.", color=grey, lw=1.4,
           label="analytical, parabolic viscosity")
    for name, mk, c, lab in [("neutral", "o-", blue, r"$k$–$\varepsilon$, neutral"),
                             ("stratified", "s-", orange, r"$k$–$\varepsilon$, stratified")]:
        pts = sorted([(r["delta"], r["F"]) for r in sw["cases"][name] if r["delta"] >= d_max]
                     + (extra if name == "stratified" else []))
        a.plot([p[0] for p in pts], [p[1] for p in pts], mk, color=c, ms=2.5, lw=1.2, label=lab)
    dr = np.linspace(-0.3, 0, 10)
    a.plot(dr, 1 + g_roms * dr, "--", color=dark, lw=1.0, label="ROMS")
    a.set_xlim(-0.36, 0.005)
    a.set_ylim(0.70, 1.01)
    a.set_xticks([-0.3, -0.2, -0.1, 0])
    a.set_xlabel(r"$\delta$")
    a.set_ylabel(r"$F=\tau_b/(\rho_0 c_{f}\bar u^2)$")
    a.legend(loc="lower right", handlelength=2.2, borderaxespad=0.1, labelspacing=0.3)
    top = a.secondary_xaxis("top", functions=(lambda d: -2 * d / (1 + d), lambda r: -r / (2 + r)))
    top.set_xticks([0.1, 0.25, 0.5, 1])
    top.set_xticklabels(["0.1", "0.25", "0.5", "1"])
    top.set_xlabel(r"horizontal Richardson number $\mathrm{Ri}_x$")
    fig.tight_layout(pad=0.3)
    (ROOT / "figures").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(ROOT / "figures" / f"fig2_friction_factor.{ext}", dpi=300,
                    metadata={"CreationDate": None} if ext == "pdf" else {})
    print(f"written: figures/fig2_friction_factor.pdf/.png  (ROMS gamma = {g_roms:.3f}; "
          f"no steady state with stratification beyond delta = {d_run})")


if __name__ == "__main__":
    main()
