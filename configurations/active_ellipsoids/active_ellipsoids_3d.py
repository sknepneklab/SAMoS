"""Active Gay-Berne ellipsoids in a periodic cubic box (three dimensions).

Prolate ellipsoids (semi-axes a > b = c, long axis along the body x axis) interact with the
Gay-Berne potential and move with overdamped (Brownian) dynamics with anisotropic friction:

    pair potential      gay_berne           (pair_style gayberne of LAMMPS)
    integrator          brownian_asphere    (fix brownian/asphere of LAMMPS)
    activity            self_propulsion along the long (body x) axis, either polar (constant
                        direction) or nematic (the direction reverses at random with rate 1/tau)

The ellipsoids start at random positions with random orientations, without overlaps (exact test
with the Perram-Wertheim contact function). See active_ellipsoids.py for the same system in a plane.

Run
    python active_ellipsoids_3d.py                       # polar activity
    python active_ellipsoids_3d.py --nematic --tau 20    # nematic activity

Output (in --outdir):
    initial.json                      initial configuration
    ellipsoids_*.vtp, ellipsoids.pvd  surfaces of the ellipsoids (open in ParaView)
    particles_*.vtp, particles.pvd    centres with director, orientation and shape tensor
                                      (ParaView: Tensor Glyph filter with ShapeTensor, sphere glyph of radius 1)
    final.json                        final configuration (can be used to continue the run)
    ellipsoids.log                    energy and velocities
"""

import argparse
import gc
import os

import numpy as np

import samos


# ----------------------------------------------------------------------------- geometry

def rotation_matrices(q):
    """Rotation matrices (body -> box frame; columns are the body axes) of unit quaternions (w, x, y, z)."""
    q = np.atleast_2d(q)
    w, x, y, z = q.T
    R = np.empty((len(q), 3, 3))
    R[:, 0] = np.column_stack([1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)])
    R[:, 1] = np.column_stack([2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)])
    R[:, 2] = np.column_stack([2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)])
    return R


def random_quaternions(n, rng):
    """Uniformly distributed orientations."""
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    return q * np.sign(q[:, :1] + (q[:, :1] == 0))        # w >= 0 (q and -q are the same rotation)


def contact_function(r12, M1, M2, iterations=60):
    """Perram-Wertheim contact function F = max_l l(1 - l) r^T [(1 - l) M1 + l M2]^{-1} r.

    M_i = R_i diag(a_i^2, b_i^2, c_i^2) R_i^T. The ellipsoids overlap if F < 1 and touch if F = 1;
    sqrt(F) is the factor by which both have to be scaled to touch. F(l) is concave, so its maximum
    is found by golden section search.
    """
    def f(lam):
        return lam * (1 - lam) * r12 @ np.linalg.solve((1 - lam) * M1 + lam * M2, r12)

    g = (np.sqrt(5.0) - 1.0) / 2.0
    lo, hi = 0.0, 1.0
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(iterations):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + g * (hi - lo)
            f2 = f(x2)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - g * (hi - lo)
            f1 = f(x1)
    return max(f1, f2)


def shape_matrices(R, semiaxes):
    return np.einsum("nij,j,nkj->nik", R, np.asarray(semiaxes, dtype=float) ** 2, R)


def overlapping_pairs(r, q, semiaxes, L, scale=1.0):
    """Pairs of ellipsoids (all of the same semi-axes, scaled by scale) that overlap in a periodic cube."""
    M = shape_matrices(rotation_matrices(q), np.asarray(semiaxes) * scale)
    reach = 2.0 * max(semiaxes) * scale
    pairs = []
    for i in range(len(r)):
        d = r[i + 1:] - r[i]
        d -= L * np.rint(d / L)
        for j in np.nonzero(np.einsum("ij,ij->i", d, d) < reach ** 2)[0]:
            if contact_function(d[j], M[i], M[i + 1 + j]) < 1.0:
                pairs.append((i, i + 1 + j))
    return pairs


def initial_configuration(path, n, a, b, phi, seed, margin=1.05):
    """Random sequential insertion of prolate ellipsoids (a, b, b) with random orientations.

    phi is the volume fraction n (4 pi/3) a b^2/L^3. Each new ellipsoid has to be at least a factor
    margin away from touching the others. Returns the box size L.
    """
    rng = np.random.default_rng(seed)
    semiaxes = np.array([a, b, b])
    L = (n * 4.0 * np.pi / 3.0 * a * b * b / phi) ** (1.0 / 3.0)
    # cells of size >= 2a (the largest distance at which two ellipsoids can touch)
    nc = max(1, int(L // (2.0 * a * margin)))
    cells = {}
    pos, quat, mats = [], [], []
    attempts = 0
    while len(pos) < n:
        attempts += 1
        if attempts > 500 * n:
            raise RuntimeError("Could not place the ellipsoids; use a smaller volume fraction.")
        r = rng.uniform(-L / 2, L / 2, 3)
        q = random_quaternions(1, rng)[0]
        M = shape_matrices(rotation_matrices(q), semiaxes * margin)[0]
        c = tuple(((r + L / 2) / L * nc).astype(int) % nc)
        ok = True
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for k in cells.get(((c[0] + dx) % nc, (c[1] + dy) % nc, (c[2] + dz) % nc), ()):
                        d = pos[k] - r
                        d -= L * np.rint(d / L)
                        if d @ d < (2.0 * a * margin) ** 2 and contact_function(d, M, mats[k]) < 1.0:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                break
        if not ok:
            continue
        cells.setdefault(c, []).append(len(pos))
        pos.append(r)
        quat.append(q)
        mats.append(M)
    conf = samos.Configuration(box=(L, L, L), periodic=True,
                               metadata={"description": "random prolate ellipsoids", "volume_fraction": phi,
                                         "seed": seed})
    conf.add_particles(np.array(pos), shape=list(semiaxes), q=np.array(quat), radius=b)
    conf.write(path)
    return L


def order_parameters(sys):
    """Polar order |<e>| and nematic order (largest eigenvalue of Q = <3/2 e e - 1/2 I>) of the long axes e."""
    e = rotation_matrices(sys.orientations)[:, :, 0]
    polar = np.linalg.norm(e.mean(axis=0))
    Q = 1.5 * np.einsum("ni,nj->ij", e, e) / len(e) - 0.5 * np.eye(3)
    return polar, np.linalg.eigvalsh(Q)[-1]


# ----------------------------------------------------------------------------- simulation

def run(n=1000, a=1.5, b=0.5, phi=0.2, v0=1.0, nematic=False, tau=20.0, temperature=0.01, steps=20000,
        dt=0.002, seed=1, outdir="ellipsoids_3d_output", dump_freq=2000, resolution=8, vtp=True, verbose=True):
    os.makedirs(outdir, exist_ok=True)
    L = initial_configuration(os.path.join(outdir, "initial.json"), n, a, b, phi, seed)

    msg = samos.Messenger(os.path.join(outdir, "messages.msg"))
    sys = samos.System(os.path.join(outdir, "initial.json"), messenger=msg)
    sigma = 2.0 * b                      # Gay-Berne sigma: the smallest diameter
    rcut = 2.0 * a + 2.0 * sigma         # beyond the range of attraction for all orientations
    nlist = samos.NeighbourList(sys, rcut=rcut, pad=0.5)
    constraints = samos.Constrainer(sys)  # no constraints: free motion in the periodic box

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
    # Friction of a slender body: moving sideways is twice as hard as along the long axis; spinning
    # about the long axis does not change anything, so it is frozen
    integrators.add("brownian_asphere", seed=seed, temperature=temperature,
                    gamma_t_eigen=[1.0, 2.0, 2.0], gamma_r_eigen=[np.inf, 2.0 * a * a, 2.0 * a * a], rng="gaussian")

    sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
    if vtp:
        sim.add_dump(samos.Dump(sys, "ellipsoids", nlist, type="vtp", freq=dump_freq, ellipsoids=True,
                                resolution=resolution, directory=outdir))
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
    parser.add_argument("--n", type=int, default=1000, help="number of ellipsoids")
    parser.add_argument("--a", type=float, default=1.5, help="long semi-axis")
    parser.add_argument("--b", type=float, default=0.5, help="short semi-axes")
    parser.add_argument("--phi", type=float, default=0.2, help="volume fraction")
    parser.add_argument("--v0", type=float, default=1.0, help="active force")
    parser.add_argument("--nematic", action="store_true", help="nematic activity (random reversals)")
    parser.add_argument("--tau", type=float, default=20.0, help="mean time between reversals (nematic activity)")
    parser.add_argument("--temperature", type=float, default=0.01, help="temperature")
    parser.add_argument("--steps", type=int, default=20000, help="number of time steps")
    parser.add_argument("--dt", type=float, default=0.002, help="time step")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--dump-freq", type=int, default=2000, help="time steps between snapshots")
    parser.add_argument("--resolution", type=int, default=8,
                        help="points around the equator of the ellipsoid surfaces in the VTP files (file size grows "
                             "as its square)")
    parser.add_argument("--outdir", default="ellipsoids_3d_output")
    args = parser.parse_args()
    _, L = run(n=args.n, a=args.a, b=args.b, phi=args.phi, v0=args.v0, nematic=args.nematic, tau=args.tau,
               temperature=args.temperature, steps=args.steps, dt=args.dt, seed=args.seed, outdir=args.outdir,
               dump_freq=args.dump_freq, resolution=args.resolution)
    print(f"Box size {L:.2f}. Output written to {args.outdir}/ (open ellipsoids.pvd in ParaView).")


if __name__ == "__main__":
    main()
