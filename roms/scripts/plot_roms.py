"""Fig. 3 of the paper from results/roms_equilibrium.json (written by analyse.py).

(a) departure of the bed stress from the barotropic twin at eps = 0.1 on the three beds;
(b) amplitude of the local (sech^2) mismatch against the imposed local depth change;
(c) amplitude of the cumulative (tanh) mismatch against the imposed set-up, with its zero crossing,
    the theoretical set-up and the hydrostatic head alone, i.e. the set-up without its frictional
    correction gamma/(2 + p).
Writes figures/fig3_roms_equilibrium.(pdf|png).
"""
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from roms_tools import GAMMA_REF, P, REPO, RESULTS


def main():
    R = json.loads((RESULTS / "roms_equilibrium.json").read_text())
    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "lines.linewidth": 1.4, "pdf.fonttype": 42, "axes.titlelocation": "left",
                         "axes.titlepad": 3})
    blue, orange, grey, dark = "#1d4e89", "#c2410c", "0.55", "0.15"
    # (a) across the top, (b) and (c) below, so that the two scans can be read
    fig = plt.figure(figsize=(13.9 * cm, 10.0 * cm))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])
    ax = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]

    x = np.array(R["x_km"])
    e1 = R["eps"]["0.1"]
    for nm, c, ls, lab in [("flat", grey, "-", "uniform bed"), ("k+0.0", blue, "--", "cumulative"),
                           ("k+1.0", orange, "-", "first order")]:
        ax[0].plot(x, 100 * np.array(e1["departure"][nm]), color=c, ls=ls, label=lab)
    ax[0].axhline(0, color="0.7", lw=0.6)
    ax[0].set_xlabel(r"$x^*$ (km)")
    ax[0].set_ylabel(r"$\tau_b/\tau_{b,\mathrm{ref}}-1$ (%)")
    ax[0].set_title(r"(a) stress mismatch, $\epsilon=0.1$")
    ax[0].set_ylim(-1.0, 2.1)
    ax[0].legend(loc="upper right", handlelength=1.6, borderaxespad=0.2)

    for key, mk, c in [("0.1", "o", blue), ("0.3", "s", orange)]:
        e = R["eps"][key]
        ax[1].plot(e["k"], 100 * np.array(e["c_sech2"]) / float(key), mk + "-", color=c, ms=3,
                   label=rf"$\epsilon={key}$")
    ax[1].axhline(0, color="0.7", lw=0.6)
    ax[1].axvline(1, color=grey, lw=0.6, ls=":")
    ax[1].set_xlabel(r"$D_1$ / theory")
    ax[1].set_ylabel(r"local mismatch / $\epsilon$ (%)")
    ax[1].set_title("(b) local part")
    ax[1].legend(loc="lower right", handlelength=1.6, borderaxespad=0.2, frameon=True,
                 facecolor="white", edgecolor="none", framealpha=1)

    s = R["setup_scan"]
    zero = s["zero_crossing"]
    head = 1.0 / (1.0 + GAMMA_REF / (2.0 + P))     # hydrostatic head, in units of the theoretical set-up
    c = ax[2]
    c.axhline(0, color="0.7", lw=0.6)
    c.axvline(1, color=grey, lw=0.6, ls=":")
    c.axvline(head, color=grey, lw=0.8, ls="-.")
    c.plot(s["factor"], 100 * np.array(s["c_tanh"]), "o-", color=blue, ms=3)
    c.plot([zero], [0], "o", ms=5, mfc="white", mec=dark, mew=1.0, zorder=5)
    c.annotate(f"{zero:.2f}", (zero, 0), xytext=(6, -10), textcoords="offset points", color=dark)
    c.text(1.0 + 0.012, 0.33, "theory", color=dark, va="center")
    c.text(head - 0.012, 0.33, "hydrostatic\nhead", color=dark, va="center", ha="right")
    c.set_xlim(0.55, 1.45)
    c.set_ylim(-0.42, 0.42)
    c.set_xlabel("set-up / theory")
    c.set_ylabel("cumulative mismatch (%)")
    c.set_title(r"(c) cumulative part, $\epsilon=0.1$")
    fig.tight_layout(pad=0.3, w_pad=1.5, h_pad=1.0)
    out = REPO / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig3_roms_equilibrium.{ext}", dpi=300,
                    metadata={"CreationDate": None} if ext == "pdf" else {})
    print(f"written: figures/fig3_roms_equilibrium.pdf/.png  (set-up zero crossing {zero:.4f}, "
          f"hydrostatic head {head:.4f} of the theoretical set-up)")


if __name__ == "__main__":
    main()
