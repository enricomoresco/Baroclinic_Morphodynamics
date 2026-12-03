"""Fig. 3 of the paper from results/roms_equilibrium.json (written by analyse.py).

ROMS against the first-order theory at eps = 0.3, along the channel:
(a) rise of the bed and of the water level above the uniform flow (cm);
(b) change of the depth-averaged velocity and of the bed stress (%).
One legend: line = theory, circles = ROMS; colour = quantity.
ROMS: the run on the bed on which the bed stress computed by ROMS is uniform (equilibrium_name()),
with the non-Boussinesq depth anomaly removed (Appendix B). Theory: first-order solution, gamma = 0.08.
Writes figures/fig3_roms_equilibrium.(pdf|png).
"""
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from roms_tools import ELL, REPO, RESULTS, XS


def main():
    R = json.loads((RESULTS / "roms_equilibrium.json").read_text())
    F = R["figure"]
    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "lines.linewidth": 1.0, "pdf.fonttype": 42, "axes.titlelocation": "left",
                         "axes.titlepad": 3})
    blue, brown, dark, red, band = "#1d4e89", "#8c5a2b", "0.15", "#b2182b", "0.93"
    xr, xu = np.array(F["x_r_km"]), np.array(F["x_u_km"])
    ro, th = F["roms"], F["theory"]
    win = R["window_km"]                              # ROMS shown over the window of the fits, 5-95 km
    pts1 = np.arange(win[0] + 1.0, win[1] + 0.1, 4.0)  # every 4 km from 6 km: bed, velocity
    pts2 = pts1[:-1] + 2.0                             # interleaved, from 8 km: water level, bed stress
    near = lambda x, pts: np.array([np.argmin(np.abs(x - q)) for q in pts])
    mk = dict(ls="none", marker="o", ms=3.6, mfc="white", mew=1.0)

    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(13.9 * cm, 9.8 * cm),
                           gridspec_kw=dict(height_ratios=[1.9, 1.0]))
    for a in ax:
        a.axvspan((XS - ELL) / 1e3, (XS + ELL) / 1e3, color=band, lw=0, zorder=0)
        a.axhline(0, color="0.6", lw=0.6, zorder=1)

    # (a) bed and water level
    a = ax[0]
    a.plot(xr, 100 * np.array(th["bed_m"]), color=brown)
    i = near(xr, pts1); a.plot(xr[i], 100 * np.array(ro["bed_m"])[i], color=brown, **mk)
    a.plot(xr, 100 * np.array(th["surface_m"]), color=blue)
    i = near(xr, pts2); a.plot(xr[i], 100 * np.array(ro["surface_m"])[i], color=blue, **mk)
    a.text(XS / 1e3, 29.5, "salinity transition", color="0.45", ha="center")
    a.set_ylim(-3, 32)
    a.set_ylabel("rise above uniform flow (cm)")
    a.set_title("(a)")

    # (b) depth-averaged velocity and bed stress
    b = ax[1]
    b.plot(xu, 100 * np.array(th["velocity"]), color=dark)
    i = near(xu, pts1); b.plot(xu[i], 100 * np.array(ro["velocity"])[i], color=dark, **mk)
    b.plot([0, 100], [0, 0], color=red)                # theory: bed stress uniform at equilibrium
    i = near(xu, pts2); b.plot(xu[i], 100 * np.array(ro["stress"])[i], color=red, **mk)
    b.set_ylim(-0.3, 1.35)
    b.set_ylabel("change (%)")
    b.set_xlabel("distance from the mouth (km)")
    b.set_xlim(0, 100)
    b.set_title("(b)")

    # one legend: line style for theory and ROMS, colour for the quantity
    handles = [Line2D([], [], color=dark, label="theory"),
               Line2D([], [], color=dark, **mk, label="ROMS"),
               Patch(color=brown, label="bed"), Patch(color=blue, label="water level"),
               Patch(color=dark, label="velocity"), Patch(color=red, label="bed stress")]
    fig.legend(handles=handles, loc="upper center", ncol=6, handlelength=1.5, handleheight=0.7,
               columnspacing=1.3, bbox_to_anchor=(0.5, 1.0), frameon=False)

    fig.tight_layout(pad=0.3, h_pad=0.8, rect=(0, 0, 1, 0.94))
    fig.align_ylabels(ax)
    out = REPO / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig3_roms_equilibrium.{ext}", dpi=300,
                    metadata={"CreationDate": None} if ext == "pdf" else {})
    print(f"written: figures/fig3_roms_equilibrium.pdf/.png  (eps {F['eps']:g}: local part {F['k_local']:.3f}, "
          f"set-up {F['f_setup']:.3f} times the theory)")


if __name__ == "__main__":
    main()
