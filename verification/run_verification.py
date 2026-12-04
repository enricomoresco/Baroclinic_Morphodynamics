"""Verification of the first-order solution (Sec. III B) and Fig. 1 of the paper.

Solves Eqs. (9)-(10) exactly for a hyperbolic-tangent density transition and compares
the result with the first-order solution, Eq. (13), for 0.005 <= eps <= 0.5 and both
eddy-viscosity shapes. Reference river: D = 10 m, z0 = 1 mm, so Lambda = ln(D/z0) = 9.21.

Fig. 1 shows the first-order solution for eps = 0.5, the largest value tested, and
gamma = 0.25, the value of the stratified 1DV k-epsilon model (Sec. IV A), which gives a
clearly visible depth change.

Output: results/verification.json and figures/fig1_verification.(pdf|png).
Run time: a few seconds.
"""
import json
from pathlib import Path

import numpy as np

from equilibrium_model import closure, first_order, solve_full

ROOT = Path(__file__).resolve().parents[1]
LAMBDA = np.log(10.0 / 1e-3)
EPS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5]
EPS_FIG = 0.5
GAMMA_FIG = 0.25

# density transition rho ~ 1 - tanh((x - 1)/0.25); G = normalized gradient, min(G) = -1
x = np.linspace(0.0, 3.0, 1501)
G = -1.0 / np.cosh((x - 1.0) / 0.25) ** 2


def main():
    out = dict(Lambda=LAMBDA, x_transition=1.0, width=0.25, shapes={})
    for shape in ("linear", "parabolic"):
        c = closure(LAMBDA, shape)
        D1, h1, eta1 = first_order(x, G, c["gamma"])
        rows = []
        for e in EPS:
            D, h = solve_full(x, G, e, c["alpha"])
            errD = np.abs(D - 1 - e * D1).max()
            errh = np.abs(h - x - e * h1).max()
            erreta = np.abs((h - D) - (x - 1) - e * eta1).max()
            rows.append(dict(eps=e, err_D=errD, err_h=errh, err_eta=erreta,
                             rel_err_depth_correction=errD / np.abs(e * D1).max()))
        small = np.log(EPS[:4])
        order = {k: float(np.polyfit(small, np.log([r[k] for r in rows[:4]]), 1)[0])
                 for k in ("err_D", "err_h", "err_eta")}
        out["shapes"][shape] = dict(alpha=c["alpha"], gamma=c["gamma"], cf=c["cf"],
                                    rows=rows, observed_order=order)
        print(f"\n{shape} eddy viscosity: alpha = {c['alpha']:.4f}, gamma = {c['gamma']:.4f}")
        print("  observed order of the error: " + ", ".join(f"{k[4:]} {v:.2f}" for k, v in order.items()))
        print("  eps     max err D   max err h   rel. err depth correction")
        for r in rows:
            print(f"  {r['eps']:<6}  {r['err_D']:.2e}    {r['err_h']:.2e}    {100 * r['rel_err_depth_correction']:5.2f} %")

    (ROOT / "results").mkdir(exist_ok=True)
    with open(ROOT / "results" / "verification.json", "w") as f:
        json.dump(out, f, indent=1)
    plot()


def plot():
    """Fig. 1: longitudinal profile, salinity and flow depth, first order, eps = EPS_FIG, gamma = GAMMA_FIG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "lines.linewidth": 1.4, "pdf.fonttype": 42, "axes.titlelocation": "left",
                         "axes.titlepad": 3})
    blue, brown, dark, water = "#1d4e89", "#8c5a2b", "0.15", "#dce9f5"

    def step(v):                                    # largest 1, 2 or 5 times a power of 10 <= v
        p = 10.0 ** np.floor(np.log10(v))
        return max(m * p for m in (1, 2, 5) if m * p <= v)

    e = EPS_FIG
    D1, h1, eta1 = first_order(x, G, GAMMA_FIG)
    print(f"Fig. 1: largest depth change {100 * e * D1.min():.2f} %, set-up {e * h1[-1]:.3f} of the depth")
    surf0, bed0 = x, x - 1.0                                          # uniform flow (order 0)
    surf1, bed1 = x + e * h1, x - 1.0 + e * eta1  # first-order solution
    salinity = 0.5 * (1.0 - np.tanh((x - 1.0) / 0.25))               # S / S_sea

    fig, ax = plt.subplots(3, 1, sharex=True, figsize=(13.9 * cm, 11.0 * cm),
                           gridspec_kw=dict(height_ratios=[1.7, 0.75, 1.0]))

    a = ax[0]
    a.fill_between(x, bed1, surf1, color=water, lw=0)
    a.axhline(0.0, color="0.6", lw=0.6)
    a.plot(x, surf0, "--", color=blue, lw=1.0)
    a.plot(x, bed0, "--", color=brown, lw=1.0)
    a.plot(x, surf1, color=blue, lw=1.8)
    a.plot(x, bed1, color=brown, lw=1.8)
    a.set_ylabel(r"elevation / $D_u^*$")
    a.set_title("(a) longitudinal profile")
    handles = [Line2D([], [], color=brown, lw=1.8, label="river bed"),
               Line2D([], [], color=blue, lw=1.8, label="free surface"),
               Line2D([], [], color=dark, lw=1.0, ls="--", label="order 0"),
               Line2D([], [], color=dark, lw=1.8, label="first order")]
    a.legend(handles=handles, loc="lower right", ncol=2, handlelength=2.2, columnspacing=1.5,
             borderaxespad=0.2)

    b = ax[1]
    b.plot(x, salinity, color=dark, lw=1.4)
    b.set_ylabel(r"$S^*/S^*_{\rm sea}$")
    b.set_title("(b) salinity and surface rise")
    b.set_ylim(-0.08, 1.12)
    b.set_yticks([0, 0.5, 1])
    rise = e * h1                       # free surface above the uniform flow
    top = rise.max()
    bb = b.twinx()                                # right axis, in blue, for the surface rise
    bb.plot(x, rise, color=blue, lw=1.8)
    bb.set_ylim(-0.08 * top, 1.12 * top)          # same proportions as the salinity axis
    bb.set_yticks([0, step(top / 2), 2 * step(top / 2)])
    bb.set_ylabel(r"surface rise $h-h_0$", color=blue)
    bb.tick_params(axis="y", colors=blue)
    bb.spines["right"].set_visible(True)
    bb.spines["right"].set_color(blue)
    bb.spines["top"].set_visible(False)

    c = ax[2]
    c.axhline(1.0, ls="--", color=dark, lw=1.0, label="order 0")
    c.plot(x, 1.0 + e * D1, color=dark, lw=1.8, label="first order")
    c.set_ylabel(r"depth / $D_u^*$")
    c.set_title("(c) flow depth")
    dmax = -e * D1.min()                          # largest depth reduction
    c.set_ylim(1.0 - 1.4 * dmax, 1.0 + 0.2 * dmax)
    dy = step(dmax / 2)
    c.set_yticks(1.0 - dy * np.arange(int(1.4 * dmax / dy) + 1))
    c.yaxis.set_major_formatter("{x:.2f}")
    c.legend(loc="lower right", handlelength=2.2, borderaxespad=0.2)
    c.set_xlabel(r"distance from the mouth, $x$ (backwater lengths)")
    c.set_xlim(0.0, 3.0)
    c.set_xticks([0, 1, 2, 3])

    fig.align_ylabels(ax)
    fig.tight_layout(pad=0.4, h_pad=0.8)
    (ROOT / "figures").mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(ROOT / "figures" / f"fig1_verification.{ext}", dpi=300,
                    metadata={"CreationDate": None} if ext == "pdf" else {})
    print("\nwritten: results/verification.json, figures/fig1_verification.pdf/.png")


if __name__ == "__main__":
    main()
