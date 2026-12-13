"""Scan the preferred shape index p0 across the solid-fluid transition of the Active Vertex Model.

For each p0, a tissue of active cells in a periodic box is simulated (see avm_periodic.py) and
two quantities are measured:

  * the observed mean cell shape index <q> = <P / sqrt(A)>, averaged over the second half of
    the run. In the fluid phase (p0 > p0* ~ 3.81) cells adopt the preferred shape, <q> ~ p0;
    in the solid phase <q> stays close to p0* (cells cannot reach their preferred shape);
  * the effective diffusion constant D = MSD(t) / (4 t) at the end of the run, which is
    practically zero in the solid and finite in the fluid.

Results are written to scan_p0.dat and, if matplotlib is available, plotted in scan_p0.png.

    python scan_p0.py [--steps 20000] [--n 256]
"""

import argparse
import os

import numpy as np

from avm_periodic import run


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--p0", type=float, nargs="+", default=[3.5, 3.6, 3.7, 3.75, 3.8, 3.85, 3.9, 4.0, 4.1, 4.2])
    parser.add_argument("--v0", type=float, default=0.1)
    parser.add_argument("--Dr", type=float, default=0.1)
    parser.add_argument("--n", type=int, default=256)
    parser.add_argument("--steps", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--outdir", default="scan_output")
    args = parser.parse_args()

    rows = []
    for p0 in args.p0:
        res = run(p0=p0, v0=args.v0, Dr=args.Dr, n=args.n, steps=args.steps, seed=args.seed,
                  outdir=os.path.join(args.outdir, f"p0_{p0:.3f}"), vtp=False)
        half = len(res["q"]) // 2
        q, dq = res["q"][half:].mean(), res["q"][half:].std()
        D = res["msd"][-1] / (4.0 * res["time"][-1])
        rows.append((p0, q, dq, D))
        print(f"p0 = {p0:.3f}   <q> = {q:.4f} +/- {dq:.4f}   D = {D:.3e}", flush=True)

    rows = np.array(rows)
    np.savetxt("scan_p0.dat", rows, header="p0  <q>  std(q)  D_eff", fmt="%.6g")
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.6), constrained_layout=True)
    ax1.errorbar(rows[:, 0], rows[:, 1], yerr=rows[:, 2], marker="o", lw=1.5, color="#1f5aa6", label="simulation")
    ax1.plot(rows[:, 0], rows[:, 0], ls="--", color="0.5", lw=1, label="$q = p_0$")
    ax1.axvline(3.81, color="#c0392b", lw=1, ls=":", label="$p_0^* = 3.81$")
    ax1.set_xlabel("preferred shape index $p_0$")
    ax1.set_ylabel(r"mean shape index $\langle q \rangle$")
    ax1.legend(frameon=False)
    ax2.semilogy(rows[:, 0], np.maximum(rows[:, 3], 1e-8), marker="o", lw=1.5, color="#1f5aa6")
    ax2.axvline(3.81, color="#c0392b", lw=1, ls=":")
    ax2.set_xlabel("preferred shape index $p_0$")
    ax2.set_ylabel(r"effective diffusion $D = \mathrm{MSD}/4t$")
    fig.savefig("scan_p0.png", dpi=150)


if __name__ == "__main__":
    main()
