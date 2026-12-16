"""Active Vertex Model (AVM) of a confluent tissue in a periodic box.

The model is described in

    D. L. Barton, S. Henkes, C. J. Weijer and R. Sknepnek,
    "Active Vertex Model for cell-resolution description of epithelial tissue mechanics",
    PLoS Comput. Biol. 13, e1005569 (2017).

Cells are the Voronoi polygons of the cell centres (the dual of their Delaunay triangulation),
and the tissue energy is

    E = sum_i [ K/2 (A_i - A0)^2 + Gamma/2 P_i^2 ] + sum_junctions Lambda l,

where A_i and P_i are the area and the perimeter of cell i, and the junction tension is set by
the preferred shape index p0 = -Lambda / (Gamma sqrt(A0)). Cell centres are self-propelled with
speed v0 along a director that undergoes rotational diffusion with rate Dr, and move with
overdamped dynamics (mobility mu = 1). T1 transitions happen naturally as the triangulation is
kept Delaunay at every time step (edge flips).

In units where A0 = pi (cells of unit radius), K = 1 and Gamma = 1, the tissue is solid for
p0 < p0* ~ 3.81 and fluid for p0 > p0* at small activity. Run

    python avm_periodic.py --p0 3.9

for a single simulation, or scan_p0.py to scan p0 across the transition.

Wet friction. By default cells feel only friction with the substrate (dry friction gamma_dry,
mobility 1/gamma_dry). With --zeta-cell, --zeta-vertex or --eta-shape the integrator
rel_velocity_wet adds dissipation between cells: friction between the centres of neighbouring
cells, between the ends of each junction (the corners of the cell polygons) and against the
deformation of each cell polygon. The velocities then follow from the force balance

    D v = F,

where the friction matrix D couples neighbouring cells. For example,

    python avm_periodic.py --p0 3.9 --zeta-cell 5 --zeta-vertex 1

With --gamma-dry 0 only the wet friction remains; the tissue as a whole can then translate
freely and the net self-propulsion force is removed (force_balance frame_reaction).

Output (in --outdir):
    initial.json                    initial configuration (random cell centres)
    cells_*.vtp, cells.pvd          cell polygons with area, perimeter, shape index, stress, ...
    particles_*.vtp, particles.pvd  cell centres with the triangulation (edges and triangles)
    avm.log                         energy and other global quantities
    messages.msg                    log of the run
Open the .pvd files in ParaView.
"""

import argparse
import gc
import os

import numpy as np

import samos


def initial_configuration(path, n, A0, seed):
    """Random cell centres in a square periodic box (random sequential addition with a minimum distance).

    The configuration is written into the JSON file `path`. Returns the box size L, chosen such
    that the average cell area is A0.
    """
    rng = np.random.default_rng(seed)
    L = np.sqrt(n * A0)
    dmin = np.sqrt(A0 / np.pi)          # one cell radius
    pts = []
    while len(pts) < n:
        p = rng.uniform(-L / 2, L / 2, 2)
        if pts:
            d = np.asarray(pts) - p
            d -= L * np.rint(d / L)
            if np.min(np.einsum("ij,ij->i", d, d)) < dmin**2:
                continue
        pts.append(p)
    pts = np.asarray(pts)
    theta = rng.uniform(0.0, 2.0 * np.pi, n)
    conf = samos.Configuration(box=(L, L, 10.0), periodic=True,
                               metadata={"description": "random AVM tissue", "seed": seed})
    # All particles are cells (boundary=False marks them as part of the tissue); the cell sheet is
    # in the xy plane (normal along z) and each cell has a self-propulsion direction n.
    conf.add_particles(pts, n=np.column_stack([np.cos(theta), np.sin(theta)]), normal=[0.0, 0.0, 1.0],
                       A0=A0, boundary=False)
    conf.write(path)
    return L


def run(p0=3.9, v0=0.1, Dr=0.1, n=256, steps=20000, dt=0.01, K=1.0, gamma=1.0, A0=np.pi, seed=1,
        outdir="avm_output", dump_freq=1000, sample_freq=100, relax=2000, vtp=True,
        gamma_dry=1.0, zeta_cell=0.0, zeta_vertex=0.0, eta_shape=0.0):
    """Run one AVM simulation and return time series of the shape index and mean square displacement.

    With zeta_cell = zeta_vertex = eta_shape = 0 cells move with mobility 1/gamma_dry (brownian_pos);
    otherwise the rel_velocity_wet integrator adds the wet (cell-cell) friction.

    The first `relax` steps (not part of the returned time series) relax the random initial
    configuration. Positions are sampled every `sample_freq` steps and unwrapped across
    periodic boundaries to compute the mean square displacement.
    """
    os.makedirs(outdir, exist_ok=True)
    datafile = os.path.join(outdir, "initial.json")
    L = initial_configuration(datafile, n, A0, seed)

    msg = samos.Messenger(os.path.join(outdir, "messages.msg"))
    sys = samos.System(datafile, messenger=msg)
    # Delaunay triangulation of cell centres. A square periodic box uses CGAL's periodic triangulation.
    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, triangulation=True)
    constraints = samos.Constrainer(sys)
    constraints.add("plane")

    pot = samos.Potential(sys)
    lam = -p0 * gamma * np.sqrt(A0)     # junction tension that sets the preferred shape index p0
    pot.add_pair("vp", nlist, K=K, gamma=gamma, params={"lambda": lam}, compute_stress=True)
    pot.add_external("self_propulsion", alpha=v0)

    integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
    integrators.set_dt(dt)
    if zeta_cell == 0.0 and zeta_vertex == 0.0 and eta_shape == 0.0:
        integrators.add("brownian_pos", seed=seed, mu=1.0 / gamma_dry)
    else:
        wet = dict(gamma=gamma_dry, zeta_cell=zeta_cell, zeta_vertex=zeta_vertex, eta_shape=eta_shape)
        if gamma_dry == 0.0:
            wet["force_balance"] = "frame_reaction"   # self-propulsion exerts a net force on the tissue
        integrators.add("rel_velocity_wet", **wet)
    integrators.add("brownian_align", seed=seed + 1, nu=Dr)

    sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
    sim.run(relax, verbose=False)

    if vtp:
        sim.add_dump(samos.Dump(sys, "cells", nlist, type="vtp", freq=dump_freq, dual=True, directory=outdir))
        sim.add_dump(samos.Dump(sys, "particles", nlist, type="vtp", freq=dump_freq, include_mesh=True,
                                directory=outdir))
    sim.add_log(samos.Logger(sys, os.path.join(outdir, "avm.log"), potential=pot, freq=dump_freq,
                             vp_energy=True, velocity=True))

    r_prev = sys.positions[:, :2].copy()
    r_unwrapped = r_prev.copy()
    r_start = r_prev.copy()
    step0 = sim.time_step
    times, msd, q_mean = [0.0], [0.0], []
    m = sys.mesh
    q_mean.append(np.mean(m.perimeters / np.sqrt(m.areas)))
    while sim.time_step - step0 < steps:
        sim.run(sample_freq - 1, verbose=False)   # run(k) performs k + 1 time steps
        r = sys.positions[:, :2]
        d = r - r_prev
        d -= L * np.rint(d / L)          # cells move much less than L/2 between samples
        r_unwrapped += d
        r_prev = r.copy()
        times.append((sim.time_step - step0) * dt)
        msd.append(np.mean(np.sum((r_unwrapped - r_start) ** 2, axis=1)))
        q_mean.append(np.mean(m.perimeters / np.sqrt(m.areas)))
    result = dict(time=np.array(times), msd=np.array(msd), q=np.array(q_mean), L=L)

    # Make sure all output is flushed and closed before returning
    del sim, integrators, pot, constraints, nlist, sys, msg, m
    gc.collect()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--p0", type=float, default=3.9, help="preferred shape index")
    parser.add_argument("--v0", type=float, default=0.1, help="self-propulsion speed")
    parser.add_argument("--Dr", type=float, default=0.1, help="rotational diffusion rate of the director")
    parser.add_argument("--n", type=int, default=256, help="number of cells")
    parser.add_argument("--steps", type=int, default=20000, help="number of time steps")
    parser.add_argument("--dt", type=float, default=0.01, help="time step")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--gamma-dry", type=float, default=1.0, help="friction with the substrate")
    parser.add_argument("--zeta-cell", type=float, default=0.0, help="friction between neighbouring cell centres")
    parser.add_argument("--zeta-vertex", type=float, default=0.0, help="friction between the ends of cell junctions")
    parser.add_argument("--eta-shape", type=float, default=0.0, help="friction against deformation of cell polygons")
    parser.add_argument("--outdir", default="avm_output")
    args = parser.parse_args()
    res = run(p0=args.p0, v0=args.v0, Dr=args.Dr, n=args.n, steps=args.steps, dt=args.dt, seed=args.seed,
              outdir=args.outdir, gamma_dry=args.gamma_dry, zeta_cell=args.zeta_cell,
              zeta_vertex=args.zeta_vertex, eta_shape=args.eta_shape)
    half = len(res["q"]) // 2
    print(f"p0 = {args.p0}:  <q> = {res['q'][half:].mean():.4f},  MSD(t = {res['time'][-1]:g}) = {res['msd'][-1]:.3f}")
    print(f"Output written to {args.outdir}/ (open cells.pvd in ParaView).")


if __name__ == "__main__":
    main()
