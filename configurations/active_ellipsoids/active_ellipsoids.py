"""Active Gay-Berne ellipsoids in a periodic plane.

Prolate ellipsoids (semi-axes a > b = c, long axis along the body x axis) interact with the
Gay-Berne potential and move with overdamped (Brownian) dynamics with anisotropic friction:

    pair potential      gay_berne           (pair_style gayberne of LAMMPS)
    integrator          brownian_asphere    (fix brownian/asphere of LAMMPS)
    activity            self_propulsion along the long (body x) axis, either polar (constant
                        direction) or nematic (the direction reverses at random with rate 1/tau)

The ellipsoids stay in the xy plane: their body z axis is along the box z axis, translation
along body z and rotations about body x and y are frozen (infinite friction).

Run
    python active_ellipsoids.py                       # polar activity
    python active_ellipsoids.py --nematic --tau 20    # nematic activity

Output (in --outdir):
    initial.json                      initial configuration
    ellipsoids_*.vtp, ellipsoids.pvd  surfaces of the ellipsoids (open in ParaView)
    particles_*.vtp, particles.pvd    centres with director, orientation and shape tensor
                                      (ParaView: Tensor Glyph filter with ShapeTensor, sphere glyph of radius 1)
    final.json                        final configuration (can be used to continue the run)
    ellipsoids.log                    energy and order parameters
"""

import argparse
import gc
import os

import numpy as np

import samos


def initial_configuration(path, n, a, b, phi, seed):
    """Random, non-overlapping prolate ellipsoids with random orientations in a square periodic box.

    phi is the area fraction (n pi a b / L^2). Overlaps are avoided by requiring that the centres
    are further apart than 2 a or, for closer pairs, that the ellipses do not intersect (tested by
    sampling points on their outlines). Returns the box size L.
    """
    rng = np.random.default_rng(seed)
    L = np.sqrt(n * np.pi * a * b / phi)
    t = np.linspace(0.0, 2.0 * np.pi, 48, endpoint=False)
    outline = np.column_stack([a * np.cos(t), b * np.sin(t)])

    def overlap(r1, th1, r2, th2):
        d = r2 - r1
        d -= L * np.rint(d / L)
        if d @ d > (2.0 * a) ** 2:
            return False
        # points of ellipse 1 inside ellipse 2 or vice versa
        for (ra, ta, rb, tb, dd) in ((r1, th1, r2, th2, d), (r2, th2, r1, th1, -d)):
            c, s = np.cos(ta), np.sin(ta)
            pts = outline @ np.array([[c, s], [-s, c]]) - dd           # ellipse a relative to the centre of b
            cb, sb = np.cos(tb), np.sin(tb)
            local = pts @ np.array([[cb, -sb], [sb, cb]])               # in the body frame of b
            if np.any((local[:, 0] / a) ** 2 + (local[:, 1] / b) ** 2 < 1.0):
                return True
        return False

    pos, theta = [], []
    attempts = 0
    while len(pos) < n:
        attempts += 1
        if attempts > 200 * n:
            raise RuntimeError("Could not place the ellipsoids; use a smaller area fraction.")
        r = rng.uniform(-L / 2, L / 2, 2)
        th = rng.uniform(0.0, 2.0 * np.pi)
        if any(overlap(r, th, p, q) for p, q in zip(pos, theta)):
            continue
        pos.append(r)
        theta.append(th)
    theta = np.array(theta)
    # rotation by theta about the box z axis: q = (cos(theta/2), 0, 0, sin(theta/2))
    q = np.column_stack([np.cos(theta / 2), np.zeros(n), np.zeros(n), np.sin(theta / 2)])
    conf = samos.Configuration(box=(L, L, 10.0), periodic=True,
                               metadata={"description": "random prolate ellipsoids", "area_fraction": phi, "seed": seed})
    conf.add_particles(np.array(pos), shape=[a, b, b], q=q, radius=b)
    conf.write(path)
    return L


def order_parameters(sys):
    """Polar and nematic order parameters of the long (body x) axes in the plane."""
    q = sys.orientations
    # body x axis of a rotation about z: (cos(theta), sin(theta)) with theta = 2 atan2(qz, qw)
    theta = 2.0 * np.arctan2(q[:, 3], q[:, 0])
    polar = np.abs(np.mean(np.exp(1j * theta)))
    nematic = np.abs(np.mean(np.exp(2j * theta)))
    return polar, nematic


def run(n=400, a=1.5, b=0.5, phi=0.35, v0=1.0, nematic=False, tau=20.0, temperature=0.01, steps=20000,
        dt=0.002, seed=1, outdir="ellipsoids_output", dump_freq=1000, vtp=True, verbose=True):
    os.makedirs(outdir, exist_ok=True)
    L = initial_configuration(os.path.join(outdir, "initial.json"), n, a, b, phi, seed)

    msg = samos.Messenger(os.path.join(outdir, "messages.msg"))
    sys = samos.System(os.path.join(outdir, "initial.json"), messenger=msg)
    sigma = 2.0 * b                      # Gay-Berne sigma: the smallest diameter
    rcut = 2.0 * a + 2.0 * sigma         # beyond the range of attraction for all orientations
    nlist = samos.NeighbourList(sys, rcut=rcut, pad=0.5)
    constraints = samos.Constrainer(sys)
    constraints.add("plane")

    pot = samos.Potential(sys)
    # Weak end-to-end (body x) contacts, as for liquid crystal mesogens
    pot.add_pair("gay_berne", nlist, epsilon=0.5, sigma=sigma, rcut=rcut, gamma=1.0, upsilon=1.0, mu=2.0,
                 epsilon_a=0.2, epsilon_b=1.0, epsilon_c=1.0)
    active = dict(alpha=v0, axis="x")
    if nematic:
        active.update(nematic=True, tau=tau, seed=seed + 2)
    pot.add_external("self_propulsion", **active)

    integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
    integrators.set_dt(dt)
    # Friction of a slender body: moving sideways is twice as hard as along the long axis
    integrators.add("brownian_asphere", seed=seed, temperature=temperature,
                    gamma_t_eigen=[1.0, 2.0, np.inf], gamma_r_eigen=[np.inf, np.inf, 2.0 * a * a], rng="gaussian")

    sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
    if vtp:
        sim.add_dump(samos.Dump(sys, "ellipsoids", nlist, type="vtp", freq=dump_freq, ellipsoids=True,
                                resolution=16, directory=outdir))
        sim.add_dump(samos.Dump(sys, "particles", nlist, type="vtp", freq=dump_freq, directory=outdir))
    sim.add_log(samos.Logger(sys, os.path.join(outdir, "ellipsoids.log"), potential=pot, freq=dump_freq,
                             velocity=True))
    history = []
    for k in range(steps // dump_freq):
        sim.run(dump_freq - 1, verbose=False)     # run(k) performs k + 1 time steps
        P, S = order_parameters(sys)
        history.append((sim.time_step, P, S))
        if verbose:
            print(f"step {sim.time_step:8d}   polar order {P:.3f}   nematic order {S:.3f}")
    sys.write_configuration(os.path.join(outdir, "final.json"), {"step": sim.time_step})
    del sim, integrators, pot, constraints, nlist, sys, msg
    gc.collect()
    return np.array(history), L


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--n", type=int, default=400, help="number of ellipsoids")
    parser.add_argument("--a", type=float, default=1.5, help="long semi-axis")
    parser.add_argument("--b", type=float, default=0.5, help="short semi-axes")
    parser.add_argument("--phi", type=float, default=0.35, help="area fraction")
    parser.add_argument("--v0", type=float, default=1.0, help="active force")
    parser.add_argument("--nematic", action="store_true", help="nematic activity (random reversals)")
    parser.add_argument("--tau", type=float, default=20.0, help="mean time between reversals (nematic activity)")
    parser.add_argument("--temperature", type=float, default=0.01, help="temperature")
    parser.add_argument("--steps", type=int, default=20000, help="number of time steps")
    parser.add_argument("--dt", type=float, default=0.002, help="time step")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--outdir", default="ellipsoids_output")
    args = parser.parse_args()
    _, L = run(n=args.n, a=args.a, b=args.b, phi=args.phi, v0=args.v0, nematic=args.nematic, tau=args.tau,
               temperature=args.temperature, steps=args.steps, dt=args.dt, seed=args.seed, outdir=args.outdir)
    print(f"Box size {L:.2f}. Output written to {args.outdir}/ (open ellipsoids.pvd in ParaView).")


if __name__ == "__main__":
    main()
