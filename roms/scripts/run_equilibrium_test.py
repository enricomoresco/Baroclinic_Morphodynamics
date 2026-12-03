"""Run the ROMS equilibrium test of Sec. IV B (fixed bed, 3 days per run).

Stage 1, for eps = 0.1, 0.3 and 0.5:
    eq_bt              barotropic twin on the uniform-flow bed (reference)
    eq_XX_flat         baroclinic run on the uniform-flow bed
    eq_XX_k+K.K        baroclinic run on the bed with the full cumulative part and K times the
                       local part of the first-order correction, K = -1, 0, 0.5, 1, 1.5, 2
Stage 2, eps = 0.1, 0.3 and 0.5:
    setup_F.F          (eps = 0.1) local part at its best-fit amplitude from stage 1,
    setup_XX_F.F       (eps = 0.3, 0.5) cumulative part scaled by F = 0.6 ... 1.4
Stage 3, eps = 0.3:
    eq_30_equilibrium  both parts at the amplitudes that cancel their signatures (Fig. 3)

A bed profile is an equilibrium for bed-load transport if and only if the bed stress it
produces is uniform: analyse.py measures the departure of each run from the reference.

usage:  python run_equilibrium_test.py [--exe path/to/romsS] [--jobs 2]
Each run takes one to two minutes on one core; the 38 runs take about 30 minutes on 2 cores.
Completed runs are skipped, so the script can be restarted.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor

from roms_tools import (EPS_LIST, FIG_EPS, KS, RUNS, SETUP_EPS, SETUP_FACTORS, amplitudes, equilibrium_name,
                        roms_exe, run_roms, setup_name, tag)


def run_all(jobs, exe, n_jobs):
    with ThreadPoolExecutor(n_jobs) as ex:
        for name in ex.map(lambda j: run_roms(*j, exe=exe), jobs):
            print("done:", name, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--exe", default=None, help="ROMS executable (default roms/romsS or $ROMS_EXE)")
    p.add_argument("--jobs", type=int, default=2, help="runs executed in parallel")
    a = p.parse_args()
    exe = roms_exe(a.exe)

    # ---- stage 1
    jobs = [("eq_bt", 0.0, 0.0, 0.0)]
    for eps in EPS_LIST:
        A_D, A_h = amplitudes(eps)
        jobs.append((f"eq_{tag(eps)}_flat", eps, 0.0, 0.0))
        jobs += [(f"eq_{tag(eps)}_k{k:+.1f}", eps, k * A_D, A_h) for k in KS]
    print(f"stage 1: {len(jobs)} runs in {RUNS}", flush=True)
    run_all(jobs, exe, a.jobs)

    # ---- stage 2: set-up scan on the bed with the best-fit local part
    from analyse import local_fit
    jobs = []
    for eps in SETUP_EPS:
        k_opt = local_fit(eps)["k_opt"]
        A_D, A_h = amplitudes(eps)
        jobs += [(setup_name(eps, f), eps, k_opt * A_D, f * A_h) for f in SETUP_FACTORS]
        print(f"stage 2, eps = {eps}: local part at {k_opt:.3f} times the theory", flush=True)
    print(f"stage 2: {len(jobs)} runs", flush=True)
    run_all(jobs, exe, a.jobs)

    # ---- stage 3: the ROMS equilibrium bed of Fig. 3
    from analyse import setup_fit
    k_opt, f_opt = local_fit(FIG_EPS)["k_opt"], setup_fit(FIG_EPS)["zero_crossing"]
    A_D, A_h = amplitudes(FIG_EPS)
    print(f"stage 3, eps = {FIG_EPS}: local part {k_opt:.3f}, set-up {f_opt:.3f} times the theory", flush=True)
    run_all([(equilibrium_name(), FIG_EPS, k_opt * A_D, f_opt * A_h)], exe, 1)
    print("all runs completed; now run analyse.py")


if __name__ == "__main__":
    main()
