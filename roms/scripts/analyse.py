"""Analysis of the ROMS equilibrium test: the ROMS numbers of Sec. IV B and Appendix C.

Reads roms/runs/*/his.nc (produced by run_equilibrium_test.py) and writes
results/roms_equilibrium.json, which plot_roms.py uses to draw Fig. 4.

Steps
1. gamma on the fixed-bed twins: median of (F - 1)/delta over 20-80 km on the uniform bed, with F
   compared with the twin at the same depth (factor (D/D_twin)^p of the logarithmic drag).
2. Each baroclinic run is compared with the barotropic twin: tau_b/tau_b,ref - 1, after removing
   the non-Boussinesq contribution of the surface-slope term (roms_tools.nonboussinesq).
3. The departure is fitted with a constant, a sech^2 (local) and a tanh (cumulative) term.
   The sech^2 coefficient changes sign where the imposed local depth change is the equilibrium one
   (k_opt); on the bed without local change it gives gamma = -c_sech2/eps.
4. Set-up scans (eps = 0.1 and 0.5): zero crossing of the tanh coefficient.
5. Check of the non-Boussinesq correction on the full first-order bed (Appendix C).
"""
import json

import numpy as np

from scipy.integrate import cumulative_trapezoid

from roms_tools import (D0, ELL, EPS_LIST, FIG_EPS, GAMMA_REF, J, KS, P, RESULTS, RUNS, SETUP_EPS, SETUP_FACTORS,
                        WINDOW, XS, amplitudes, coords, corrected_departure, equilibrium_name, fit_shapes, last,
                        nonboussinesq, rms_departure, setup_name, stress_departure, tag, window_mask)


def gamma_fixed_bed(eps=0.1, runs=RUNS):
    """Median of (F - 1)/delta over 20-80 km in the fixed-bed twins on the uniform-flow bed.

    F compares the bed stress with that of the barotropic twin at the same depth-averaged velocity
    and depth: the ratio of tau_b/ubar^2 is multiplied by (D/D_twin)^p, the depth dependence of the
    logarithmic drag coefficient. Without this factor (key 'raw') the estimate is biased by the
    depth difference between the two runs, of opposite sign on the two sides of the transition.
    """
    prm = json.loads((runs / f"eq_{tag(eps)}_flat" / "params.json").read_text())
    xr, xu = coords(runs)

    def load(run):
        z, h = last(run, "zeta", runs)[J], last(run, "bath", runs)[J]
        S = last(run, "salt", runs)[:, J].mean(0)              # depth-averaged salinity
        return dict(ub=last(run, "ubar", runs)[J], bs=last(run, "bustr", runs)[J],
                    D=0.5 * (h[1:] + h[:-1] + z[1:] + z[:-1]), zx=np.diff(z) / np.diff(xr),
                    Sx=np.diff(S) / np.diff(xr))
    bt, bc = load("eq_bt"), load(f"eq_{tag(eps)}_flat")
    F_raw = (bc["bs"] / bc["ub"] ** 2) / (bt["bs"] / bt["ub"] ** 2)
    F = F_raw * (bc["D"] / bt["D"]) ** P
    with np.errstate(divide="ignore", invalid="ignore"):
        delta = bc["D"] * prm["scoef"] * bc["Sx"] / (2.0 * bc["zx"])  # Eq. (4), rho_x = rho0 beta S_x
    m = (xu > 20e3) & (xu < 80e3) & (np.abs(delta) > 0.02)
    g, g_raw = (F[m] - 1.0) / delta[m], (F_raw[m] - 1.0) / delta[m]
    q = lambda a: [float(np.percentile(a, 25)), float(np.percentile(a, 75))]
    return dict(median=float(np.median(g)), iqr=q(g), raw=dict(median=float(np.median(g_raw)), iqr=q(g_raw)),
                delta_peak=float(delta[m].min()), delta=delta[m].tolist(), F=F[m].tolist())


def local_fit(eps, runs=RUNS):
    """Fits of the k series for one eps: sech^2 and tanh coefficients, rms, k_opt, gamma."""
    xr, xu = coords(runs)
    cs, ct, rms = [], [], []
    for k in KS:
        r = corrected_departure(f"eq_{tag(eps)}_k{k:+.1f}", runs=runs)
        c = fit_shapes(xu, r)
        cs.append(float(c[1])); ct.append(float(c[2])); rms.append(rms_departure(xu, r))
    k_opt = float(np.interp(0.0, cs, KS))                   # sech^2 coefficient increases with k
    gamma = -cs[KS.index(0.0)] / eps                        # local stress deficit, no local depth change
    return dict(k=KS, c_sech2=cs, c_tanh=ct, rms_k=rms, k_opt=k_opt, gamma_local=gamma)


def setup_fit(eps, runs=RUNS):
    """tanh coefficient of the set-up scan and its zero crossing (cumulative part, in units of the theory)."""
    xr, xu = coords(runs)
    ct, cs = [], []
    for f in SETUP_FACTORS:
        c = fit_shapes(xu, corrected_departure(setup_name(eps, f), runs=runs))
        cs.append(float(c[1])); ct.append(float(c[2]))
    return dict(factor=SETUP_FACTORS, c_tanh=ct, c_sech2=cs,
                zero_crossing=float(np.interp(0.0, ct, SETUP_FACTORS)))     # c_tanh increases with F


def profiles(eps, runs=RUNS):
    """Fig. 4: bed, water level, depth-averaged velocity and bed stress on the ROMS equilibrium bed,
    as departures from the barotropic twin, with the theory (first order, gamma = GAMMA_REF).
    The non-Boussinesq depth anomaly is removed from the water level and the velocity."""
    run = equilibrium_name(eps)
    xr, xu = coords(runs)
    A_D, A_h = amplitudes(eps)
    zt, ht = last("eq_bt", "zeta", runs)[J], last("eq_bt", "bath", runs)[J]
    z, h = last(run, "zeta", runs)[J], last(run, "bath", runs)[J]
    f = (1000.0 + last(run, "rho", runs)[-1, J]) / (1000.0 + last("eq_bt", "rho", runs)[-1, J])
    dD = cumulative_trapezoid(np.gradient(zt, xr) * (1.0 / f - 1.0), xr, initial=0.0)
    Du, dDu = np.interp(xu, xr, zt + ht), np.interp(xu, xr, dD)
    vel = last(run, "ubar", runs)[J] / last("eq_bt", "ubar", runs)[J] - 1.0 + dDu / Du
    sech2 = lambda x: 1.0 / np.cosh((x - XS) / ELL) ** 2
    th_surf = A_h * (np.tanh((xr - XS) / ELL) - np.tanh(-XS / ELL))
    prm = json.loads((runs / run / "params.json").read_text())
    return dict(run=run, eps=eps, k_local=prm["AD"] / A_D, f_setup=prm["Ah"] / A_h,
                x_r_km=(xr / 1e3).tolist(), x_u_km=(xu / 1e3).tolist(),
                roms=dict(bed_m=(-(h - ht)).tolist(), surface_m=(z - zt - dD).tolist(), velocity=vel.tolist(),
                          stress=corrected_departure(run, runs=runs).tolist(), nonboussinesq_depth_m=dD.tolist()),
                theory=dict(bed_m=(th_surf + A_D * sech2(xr)).tolist(), surface_m=th_surf.tolist(),
                            velocity=(D0 / (D0 - A_D * sech2(xu)) - 1.0).tolist()))


def main(runs=RUNS):
    xr, xu = coords(runs)
    m = window_mask(xu)
    out = dict(gamma_ref=GAMMA_REF, window_km=[w / 1e3 for w in WINDOW], x_km=(xu[m] / 1e3).tolist(),
               gamma_fixed_bed=gamma_fixed_bed(runs=runs), eps={})
    bt = last("eq_bt", "bustr", runs)[J][m]
    out["twin_stress_rms_variation"] = float(np.std(bt / bt.mean()))
    g = out["gamma_fixed_bed"]
    print(f"fixed-bed twins, eps = 0.1: gamma = {g['median']:.4f} (IQR {g['iqr'][0]:.3f}-{g['iqr'][1]:.3f}); "
          f"without the depth factor {g['raw']['median']:.4f} (IQR {g['raw']['iqr'][0]:.3f}-{g['raw']['iqr'][1]:.3f})")

    for eps in EPS_LIST:
        A_D, A_h = amplitudes(eps)
        fit = local_fit(eps, runs)
        gf = gamma_fixed_bed(eps, runs)
        fit["gamma_fixed_bed"] = gf
        print(f"\nfixed-bed twins, eps = {eps}: gamma = {gf['median']:.4f} "
              f"(IQR {gf['iqr'][0]:.3f}-{gf['iqr'][1]:.3f}), peak delta {gf['delta_peak']:.3f}")
        rms = {nm: rms_departure(xu, corrected_departure(f"eq_{tag(eps)}_{nm}", runs=runs))
               for nm in ("flat", "k+0.0", "k+1.0")}
        dep, dep_raw = {}, {}
        for nm in ("flat", "k+0.0", "k+1.0"):
            r = corrected_departure(f"eq_{tag(eps)}_{nm}", runs=runs)[m]
            dep[nm] = (r - r.mean()).tolist()
            dep_raw[nm] = r.tolist()
        # non-Boussinesq check on the full first-order bed
        run = f"eq_{tag(eps)}_k+1.0"
        pred, finv = nonboussinesq(run, runs=runs)
        sim = stress_departure(run, runs=runs)
        i1, i2 = np.argmin(np.abs(xu - 47.5e3)), np.argmin(np.abs(xu - 92.5e3))
        c = fit_shapes(xu, corrected_departure(run, runs=runs))
        arg = (xu[m] - XS) / ELL
        resid = corrected_departure(run, runs=runs)[m] - (c[0] + c[1] / np.cosh(arg) ** 2 + c[2] * np.tanh(arg))
        nb = dict(one_over_f_minus_1=float(finv[i2]), predicted_drop=float(pred[i1] - pred[i2]),
                  simulated_drop=float(sim[i1] - sim[i2]), fit_residual_rms=float(np.sqrt(np.mean(resid ** 2))))
        # level at the mouth: discharge clamped at both ends, so the volume of water is conserved
        zt = last("eq_bt", "zeta", runs)[J][0]
        nb["mouth_level_shift_m"] = {nm: float(last(f"eq_{tag(eps)}_{nm}", "zeta", runs)[J][0] - zt)
                                     for nm in ("flat", "k+1.0")}
        out["eps"][str(eps)] = dict(A_D_m=A_D, A_h_m=A_h, total_setup_m=2 * A_h, rms=rms, departure=dep,
                                    departure_raw=dep_raw, nonboussinesq_check=nb, **fit)
        print(f"\neps = {eps}: theory A_D = {100 * A_D:.2f} cm (local), cumulative rise = {100 * 2 * A_h:.2f} cm")
        print("  rms departure (%): uniform bed {:.3f}, cumulative part only {:.3f}, first-order bed {:.3f}"
              .format(*(100 * rms[k] for k in ("flat", "k+0.0", "k+1.0"))))
        print("  sech^2 coefficient (%) vs k:", " ".join(f"{100 * c:+.3f}" for c in fit["c_sech2"]))
        print(f"  k_opt = {fit['k_opt']:.3f}  ->  gamma = {fit['k_opt'] * GAMMA_REF:.4f}"
              f" ({fit['k_opt'] * GAMMA_REF / g['median']:.3f} times the measured {g['median']:.4f});"
              f"  local deficit on the bed without local change -> gamma = {fit['gamma_local']:.4f}")
        print(f"  non-Boussinesq: 1/f - 1 = {100 * nb['one_over_f_minus_1']:.2f}% at 92.5 km; stress drop "
              f"47.5-92.5 km predicted {100 * nb['predicted_drop']:.2f}%, simulated {100 * nb['simulated_drop']:.2f}%,"
              f" fit residual {100 * nb['fit_residual_rms']:.3f}%")
        print("  level at the mouth relative to the twin (cm): "
              + ", ".join(f"{nm} {100 * v:+.2f}" for nm, v in nb["mouth_level_shift_m"].items()))

    out["setup_scans"] = {}
    for eps in SETUP_EPS:
        k_opt = out["eps"][str(eps)]["k_opt"]
        sf = setup_fit(eps, runs)
        ct, cs, zero = sf["c_tanh"], sf["c_sech2"], sf["zero_crossing"]
        # non-Boussinesq check on the bed with the fitted local part and the theoretical set-up
        run = setup_name(eps, 1.0)
        pred = nonboussinesq(run, runs=runs)[0]
        sim = stress_departure(run, runs=runs)
        i1, i2 = np.argmin(np.abs(xu - 47.5e3)), np.argmin(np.abs(xu - 92.5e3))
        out["setup_scans"][str(eps)] = dict(eps=eps, k_local=k_opt, factor=SETUP_FACTORS, c_tanh=ct,
                                            c_sech2=cs, zero_crossing=zero,
                                            nonboussinesq_drop=dict(predicted=float(pred[i1] - pred[i2]),
                                                                    simulated=float(sim[i1] - sim[i2])))
        print(f"\nset-up scan (eps = {eps}, local part at k = {k_opt:.3f}): tanh coefficient (%) "
              + " ".join(f"{100 * c:+.3f}" for c in ct) + f"  ->  zero at {zero:.3f} times the theory")
        print(f"  non-Boussinesq on the bed with fitted local part and theoretical set-up: drop predicted "
              f"{100 * (pred[i1] - pred[i2]):.2f}%, simulated {100 * (sim[i1] - sim[i2]):.2f}%")
    out["setup_scan"] = out["setup_scans"]["0.1"]               # name used by the first version

    fig = profiles(FIG_EPS, runs)
    out["figure"] = fig
    r, t = fig["roms"], fig["theory"]
    m_u = window_mask(xu)
    print(f"\nFig. 4, eps = {FIG_EPS}, run {fig['run']} (local {fig['k_local']:.3f}, set-up {fig['f_setup']:.3f}):")
    print(f"  set-up at 95 km: ROMS {100 * np.interp(95, fig['x_r_km'], r['surface_m']):.1f} cm, "
          f"theory {100 * np.interp(95, fig['x_r_km'], t['surface_m']):.1f} cm; bed rise at 50 km: ROMS "
          f"{100 * np.interp(50, fig['x_r_km'], r['bed_m']):.1f} cm, theory {100 * np.interp(50, fig['x_r_km'], t['bed_m']):.1f} cm")
    print(f"  velocity at 50 km: ROMS {100 * np.interp(50, fig['x_u_km'], r['velocity']):.2f}%, theory "
          f"{100 * np.interp(50, fig['x_u_km'], t['velocity']):.2f}%; bed stress: largest departure "
          f"{100 * np.abs(np.array(r['stress'])[m_u]).max():.2f}% over 5-95 km")

    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "roms_equilibrium.json").write_text(json.dumps(out, indent=1))
    print("\nwritten: results/roms_equilibrium.json")


if __name__ == "__main__":
    main()
