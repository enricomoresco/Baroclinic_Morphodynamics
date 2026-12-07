"""Response to prescribed salinity distributions (Sec. V B and Fig. 5 of the paper).

Reference river: depth D_u = 10 m, velocity U_u = 1 m/s, roughness z0 = 1 mm; friction coefficient of
the depth-averaged logarithmic law with linear eddy viscosity, c_f = (kappa/(ln(D_u/z0) - 3/2))^2, and
slope s = c_f U_u^2/(g D_u) (Eq. 1), about 2.9e-5. Sea salinity 30 psu, haline contraction
beta = 7.7e-4 /psu, salt-intrusion length L_s = 40 km, hence eps_L = beta D_u S_sea/(2 s L_s) = 0.10.

Salinity distributions (x landward from the mouth):
  Van der Burgh family, Eq. (22): S = S_sea (1 - x/L_s)^(1/K) for x < L_s, with K = 0.6 and K = 1 (linear);
  front: S = S_sea [1 - tanh((x - x_f)/L_f)]/2, x_f = 20 km, L_f = 8 km.
First-order response, Eq. (17): local depth change Delta D = (5/11) gamma delta_0 D_u, with
delta_0 = beta D_u (dS/dx)/(2 s); set-up Delta h = (1 + 17 gamma/33)(beta D_u/2)[S(0) - S(x)].

Fig. 5: (a) salinity, (b) depth reduction and (c) surface rise for gamma = 0.074, one legend above the panels;
dotted in (c): the hydrostatic head beta S_sea D_u/2.

Usage: python fig4_response.py [output.pdf]     (default: figures/fig4_families.pdf; a png is written alongside)
Expected (Sec. V B): max |delta_0| = 0.17, 0.10, 0.25; max shoaling per unit gamma 76, 46, 114 cm, that is
5.6, 3.4, 8.4 cm for gamma = 0.074 and 23, 14, 34 cm for gamma = 0.3; set-up 12.0 cm (gamma = 0.074) and
13.3 cm (gamma = 0.3), hydrostatic head 11.6 cm, about 1% less for the front.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
G, KAPPA, BETA = 9.81, 0.41, 7.7e-4
D, U, Z0, S_SEA, LS = 10.0, 1.0, 1e-3, 30.0, 40e3
CF = (KAPPA / (np.log(D / Z0) - 1.5)) ** 2
SLOPE = CF * U ** 2 / (G * D)
GAMMA_FIG = 0.074
x = np.linspace(0.0, 60e3, 6001)


def van_der_burgh(K):
    return S_SEA * np.clip(1 - x / LS, 0, None) ** (1 / K)


def front(xf=20e3, lf=8e3):
    return S_SEA * (1 - np.tanh((x - xf) / lf)) / 2


def response(S, gamma):
    delta0 = BETA * D * np.gradient(S, x) / (2 * SLOPE)
    dD = 5 / 11 * gamma * delta0 * D
    dh = (1 + 17 / 33 * gamma) * BETA * D / 2 * (S[0] - S)
    return delta0, dD, dh


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures" / "fig4_families.pdf"
    cases = [("Van der Burgh", van_der_burgh(0.6), "#1d4e89"), ("linear", van_der_burgh(1.0), "#c2410c"),
             ("front", front(), "0.15")]
    head = BETA * S_SEA * D / 2
    print(f"c_f = {CF:.5f}, s = {SLOPE:.2e}, eps_L = {BETA * D * S_SEA / (2 * SLOPE * LS):.3f}, "
          f"hydrostatic head = {100 * head:.1f} cm")
    # same style as Figs. 4 and 6: 8-pt fonts, thin lines, one legend
    cm = 1 / 2.54
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                         "lines.linewidth": 1.0, "pdf.fonttype": 42, "axes.titlelocation": "left",
                         "axes.titlepad": 3})
    fig, ax = plt.subplots(1, 3, figsize=(13.9 * cm, 5.4 * cm))
    for name, S, c in cases:
        delta0, dD1, _ = response(S, 1.0)
        _, dD, h074 = response(S, GAMMA_FIG)
        _, dD3, h03 = response(S, 0.3)
        print(f"{name:14s} max|delta0| = {np.abs(delta0).max():.3f}   max shoaling per unit gamma = "
              f"{-100 * dD1.min():.0f} cm ({-100 * dD.min():.1f} cm for gamma {GAMMA_FIG}, "
              f"{-100 * dD3.min():.0f} cm for gamma 0.3)   set-up = {100 * h074[-1]:.1f} cm (gamma {GAMMA_FIG}), "
              f"{100 * h03[-1]:.1f} cm (gamma 0.3)")
        ax[0].plot(x / 1e3, S, color=c, label=name)
        ax[1].plot(x / 1e3, -100 * dD, color=c)
        ax[2].plot(x / 1e3, 100 * h074, color=c)
    ax[2].axhline(100 * head, color="0.5", ls=":", lw=1.0)
    ax[0].set_ylabel("salinity (psu)")
    ax[0].set_ylim(0, 33)
    ax[0].set_yticks([0, 10, 20, 30])
    ax[1].set_ylabel("depth reduction (cm)")
    ax[1].set_ylim(0, 9.5)
    ax[1].set_yticks([0, 2, 4, 6, 8])
    ax[2].set_ylabel("surface rise (cm)")
    ax[2].set_ylim(0, 14)
    ax[2].set_yticks([0, 4, 8, 12])
    for a, t in zip(ax, "abc"):
        a.set_title(f"({t})")
        a.set_xlim(0, 60)
        a.set_xticks([0, 20, 40, 60])
    ax[1].set_xlabel("distance from the mouth (km)")
    handles, labels = ax[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, handlelength=1.6, columnspacing=1.6,
               bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.tight_layout(pad=0.3, w_pad=1.2, rect=(0, 0, 1, 0.9))
    out.parent.mkdir(exist_ok=True)
    for path in (out, out.with_suffix(".png")):
        fig.savefig(path, dpi=300, metadata={"CreationDate": None} if path.suffix == ".pdf" else {})
    print("written:", out, "and", out.with_suffix(".png"))


if __name__ == "__main__":
    main()
