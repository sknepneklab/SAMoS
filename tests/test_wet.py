"""Tests of the rel_velocity_wet integrator: overdamped tissue dynamics with dry and wet (cell-cell)
friction (adapted from AJM) for the active vertex model.

Run with:  PYTHONPATH=python python -m pytest tests
"""

import gc

import numpy as np
import pytest

import samos
from test_avm import CELLS_FIXED, Tissue, random_centres, write_cells, read_vtp


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield tmp_path
    gc.collect()


COEF = {1: dict(gamma=0.3, zeta_cell=1.0, zeta_vertex=0.4, eta_shape=0.7),
        2: dict(gamma=0.1, zeta_cell=2.5, zeta_vertex=1.3, eta_shape=0.2)}
L = 14.0


class WetTissue(Tissue):
    """Periodic heterotypic tissue (vertex-particle potential) with the wet integrator."""

    def __init__(self, workdir, n=60, seed=3, centroid=False, coef=COEF, active=False, wet=None, **vp):
        x, y = random_centres(n, L, L, seed)
        write_cells(workdir / "cells.dat", x, y, 1 + np.arange(n) % 2)
        super().__init__(workdir / "cells.dat", (L, L, 10.0), True, centroid=centroid, lam=vp.pop("lam", -4.0), **vp)
        if active:
            self.pot.add_external("self_propulsion", alpha=0.5)
        self.integrate("rel_velocity_wet", coef, **(wet or {}))

    def integrate(self, name, coef=None, dt=0.01, **params):
        self.cons = samos.Constrainer(self.sys)
        self.cons.add("plane")
        self.im = samos.IntegratorManager(self.sys, self.cons, self.pot, None, self.nlist)
        self.im.set_dt(dt)
        self.im.add(name, **params)
        self.sim = samos.Simulation(self.sys, self.im, self.cons, self.pot, None, self.nlist)
        if name == "rel_velocity_wet":
            self.wet = self.im.get(name, params.get("group", "all"))
            for typ, c in (coef or {}).items():
                self.wet.set_type_params(type=typ, **c)

    def forces(self):
        self.sys.reset_forces()
        self.pot.compute()
        return self.sys.forces.copy()

    def run(self, steps):
        self.sim.run(steps - 1, verbose=False)


def types_of(sys):
    return np.array([sys[i].type for i in range(len(sys))])


def rayleigh(t, v, coef, eps=1e-6):
    """2 R(v) from the definitions of the rates, with the velocities of the polygon corners obtained by
    finite differences of the cell polygons (independent of the Jacobians used by the integrator)."""
    s, n = t.sys, len(t.sys)
    types = types_of(s)
    r0 = s.positions.copy()

    def polygons(r):
        s.positions = r
        s.update_mesh()
        return [s.mesh.cell_polygon(i)[:, :2].copy() for i in range(n)]

    up, um, P = polygons(r0 + eps * v), polygons(r0 - eps * v), polygons(r0)
    U = [(a - b) / (2 * eps) for a, b in zip(up, um)]
    key = lambda c: tuple(np.round((c + L / 2) % L, 6) % round(L, 6))
    zsum, zcnt = {}, {}
    for i in range(n):
        for c in P[i]:
            k = key(c)
            zsum[k] = zsum.get(k, 0.0) + coef[types[i]]["zeta_vertex"]
            zcnt[k] = zcnt.get(k, 0) + 1
    R = dict(dry=0.0, cell_contact=0.0, vertex_edge=0.0, cell_shape=0.0)
    for i in range(n):
        ci, m = coef[types[i]], len(P[i])
        R["dry"] += ci["gamma"] * v[i] @ v[i]
        across = s.mesh.junction_neighbours(i)
        for k in range(m):
            j = across[(k + 1) % m]
            if j < i:                       # every junction once
                continue
            a, b = key(P[i][k]), key(P[i][(k + 1) % m])
            du = U[i][(k + 1) % m] - U[i][k]
            R["vertex_edge"] += 0.5 * (zsum[a] / zcnt[a] + zsum[b] / zcnt[b]) * du @ du
            dv = v[i] - v[j]
            R["cell_contact"] += 0.5 * (ci["zeta_cell"] + coef[types[j]]["zeta_cell"]) * dv @ dv
        R["cell_shape"] += ci["eta_shape"] / m * np.sum((U[i] - U[i].mean(axis=0)) ** 2)
    s.positions = r0
    s.update_mesh()
    return R


def planar(D, n):
    return D.reshape(n, 3, n, 3)[:, :2, :, :2].reshape(2 * n, 2 * n)


# ----------------------------------------------------------------------------- friction matrix

@pytest.mark.parametrize("centroid", [False, True])
def test_friction_matrix_is_the_rayleigh_function(workdir, centroid):
    t = WetTissue(workdir, centroid=centroid)
    n = len(t.sys)
    particles, D = t.wet.friction_matrix()
    assert list(particles) == list(range(n))
    assert np.allclose(D, D.T, atol=1e-12 * np.abs(D).max())
    D3 = D.reshape(n, 3, n, 3)
    assert np.abs(D3[:, :2, :, 2]).max() == 0.0 and np.abs(D3[:, 2, :, :2]).max() == 0.0
    Dxy = planar(D, n)
    assert np.linalg.eigvalsh(Dxy)[0] > 0.0              # positive dry friction everywhere
    rng = np.random.default_rng(1)
    for _ in range(3):
        v = np.zeros((n, 3))
        v[:, :2] = rng.normal(size=(n, 2))
        R = rayleigh(t, v, COEF)
        assert all(x > 0 for x in R.values())
        assert v[:, :2].ravel() @ Dxy @ v[:, :2].ravel() == pytest.approx(sum(R.values()), rel=1e-7)


def test_wet_friction_annihilates_translations(workdir):
    coef = {k: dict(c, gamma=0.0) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef)
    n = len(t.sys)
    _, D = t.wet.friction_matrix()
    Dxy = planar(D, n)
    for a in range(2):
        e = np.zeros((n, 2))
        e[:, a] = 1.0
        assert np.abs(Dxy @ e.ravel()).max() < 1e-9 * np.abs(Dxy).max()
    w = np.linalg.eigvalsh(Dxy)
    assert np.sum(w < 1e-9 * w[-1]) == 2                  # only the two translations
    # rigid rotations are dissipated (relative velocities do not vanish)
    r = t.sys.positions[:, :2]
    rot = np.column_stack([-r[:, 1], r[:, 0]])
    rot -= rot.mean(axis=0)
    assert rot.ravel() @ Dxy @ rot.ravel() > 0.0


# ----------------------------------------------------------------------------- velocities

def gauge_solve(D, F, n):
    """Dense solution of D v = F with zero mean velocity (Lagrange multipliers for the translations)."""
    Q = np.zeros((2 * n, 2))
    Q[0::2, 0] = Q[1::2, 1] = 1.0
    A = np.block([[D, Q], [Q.T, np.zeros((2, 2))]])
    return np.linalg.solve(A, np.concatenate([F, [0.0, 0.0]]))[:2 * n].reshape(n, 2)


@pytest.mark.parametrize("centroid", [False, True])
def test_velocities_with_dry_friction(workdir, centroid):
    t = WetTissue(workdir, centroid=centroid)
    n = len(t.sys)
    F = t.forces()
    v = t.wet.solve_velocities()
    _, D = t.wet.friction_matrix()
    expected = np.linalg.solve(planar(D, n), F[:, :2].ravel()).reshape(n, 2)
    assert np.allclose(v[:, :2], expected, atol=1e-8 * np.abs(expected).max())
    d = t.wet.diagnostics
    assert d["gauges"] == 0 and d["relative_residual"] < 1e-9
    # dissipated power = F.v = v.D.v, split between the mechanisms like the Rayleigh function
    assert d["power_total"] == pytest.approx(np.sum(F * v), rel=1e-8)
    R = rayleigh(t, v, COEF)
    for name in R:
        assert d["power_" + name] == pytest.approx(R[name], rel=1e-6)
    # friction forces balance the applied forces
    assert np.allclose(t.wet.friction_forces("total") + F, 0.0, atol=1e-8 * np.abs(F).max())
    total = sum(t.wet.friction_forces(m) for m in ("dry", "cell_contact", "vertex_edge", "cell_shape"))
    assert np.allclose(total, t.wet.friction_forces("total"))


def test_velocities_without_dry_friction(workdir):
    coef = {k: dict(c, gamma=0.0) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef)
    n = len(t.sys)
    F = t.forces()
    assert np.abs(F[:, :2].sum(axis=0)).max() < 1e-10        # internal forces
    v = t.wet.solve_velocities()
    _, D = t.wet.friction_matrix()
    expected = gauge_solve(planar(D, n), F[:, :2].ravel(), n)
    assert np.allclose(v[:, :2], expected, atol=1e-8 * np.abs(expected).max())
    assert np.abs(v[:, :2].mean(axis=0)).max() < 1e-12
    assert t.wet.diagnostics["gauges"] == 1


def test_only_dry_friction_is_brownian_pos(workdir):
    """zeta = eta = 0: the integrator is brownian_pos with mu = 1/gamma (at zero temperature)."""
    traj = []
    for name in ("rel_velocity_wet", "brownian_pos"):
        t = WetTissue(workdir, coef={1: dict(gamma=2.0, zeta_cell=0.0, zeta_vertex=0.0, eta_shape=0.0),
                                     2: dict(gamma=2.0, zeta_cell=0.0, zeta_vertex=0.0, eta_shape=0.0)})
        if name == "brownian_pos":
            t.integrate("brownian_pos", seed=1, gamma_t=2.0, temperature=0.0)
        t.run(200)
        traj.append(t.sys.positions.copy())
        del t
        gc.collect()
    assert np.allclose(traj[0], traj[1], atol=1e-10)


def test_uniform_force_is_not_affected_by_wet_friction(workdir):
    """Wet rates vanish for a uniform translation: a uniform extra force f moves all cells by f/gamma."""
    coef = {k: dict(c, gamma=0.5) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef)
    v0 = (t.forces(), t.wet.solve_velocities())[1]
    t.sys.directors = np.tile([0.6, 0.8, 0.0], (len(t.sys), 1))
    t.pot.add_external("self_propulsion", alpha=0.3)
    t.forces()
    v1 = t.wet.solve_velocities()
    assert np.allclose(v1 - v0, np.array([0.6, 0.8, 0.0]) * 0.3 / 0.5, atol=1e-8)


# ----------------------------------------------------------------------------- dynamics

def test_passive_relaxation_dissipates_energy(workdir):
    coef = {k: dict(c, gamma=0.05) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef)
    dt = 0.002
    t.integrate("rel_velocity_wet", coef, dt=dt)
    E = [t.energy_forces()[0]]
    rate = []
    for step in range(150):
        t.run(1)
        rate.append(t.wet.diagnostics["power_total"])
        E.append(t.energy_forces()[0])
    dE = np.diff(E)
    assert np.all(dE < 0.0)
    # dE/dt = -F.v = -(dissipated power), to first order in dt
    assert np.allclose(dE / dt, -np.array(rate), rtol=0.05)


def test_active_periodic_tissue(workdir):
    """Self propulsion: the net force is removed by the frame (frame_reaction); the mean velocity stays zero."""
    coef = {k: dict(c, gamma=0.0) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef, active=True, wet=dict(force_balance="frame_reaction", max_move=0.5))
    t.im.add("brownian_align", seed=2, nu=0.5)
    t.run(300)
    d = t.wet.diagnostics
    assert d["frame_reaction"] > 0.0 and d["gauges"] == 1
    assert np.abs(t.sys.velocities[:, :2].mean(axis=0)).max() < 1e-10
    m = t.sys.mesh
    assert np.isclose(m.areas.sum(), L * L, rtol=1e-12)


def test_open_tissue_with_fixed_boundary(workdir):
    """cells_fixed: boundary particles do not move and anchor the tissue (no dry friction needed)."""
    t = Tissue(CELLS_FIXED / "fixed.input", (100, 100, 10), False, boundary=CELLS_FIXED / "fixed.boundary")
    cons = samos.Constrainer(t.sys)
    cons.add("plane")
    im = samos.IntegratorManager(t.sys, cons, t.pot, None, t.nlist)
    im.set_dt(0.01)
    im.add("rel_velocity_wet", group="internal", gamma=0.0, zeta_cell=1.0, zeta_vertex=0.5, eta_shape=0.5)
    wet = im.get("rel_velocity_wet", "internal")
    t.sys.reset_forces()
    t.pot.compute()
    F = t.sys.forces.copy()
    v = wet.solve_velocities()
    particles, D = wet.friction_matrix()
    n = len(particles)
    expected = np.linalg.solve(planar(D, n), F[particles, :2].ravel()).reshape(n, 2)
    assert np.allclose(v[particles, :2], expected, atol=1e-8 * np.abs(expected).max())
    fixed = np.setdiff1d(np.arange(len(t.sys)), particles)
    assert len(fixed) > 0 and np.all(v[fixed] == 0.0)
    assert wet.diagnostics["gauges"] == 0
    sim = samos.Simulation(t.sys, im, cons, t.pot, None, t.nlist)
    r0 = t.sys.positions.copy()
    sim.run(49, verbose=False)
    assert np.all(t.sys.positions[fixed] == r0[fixed])
    assert np.abs(t.sys.positions[particles] - r0[particles]).max() > 0.0


def test_wet_forces_in_vtp(workdir):
    t = WetTissue(workdir)
    t.sim.add_dump(samos.Dump(t.sys, "p", t.nlist, type="vtp", freq=1, record_force_types=True))
    t.run(3)
    gc.collect()
    vtp = read_vtp(workdir / "p_0000000002.vtp")
    for m in ("dry", "cell_contact", "vertex_edge", "cell_shape"):
        assert np.abs(vtp["point"]["Force_wet_" + m]).max() > 0.0


# ----------------------------------------------------------------------------- checks and errors

def test_parameters(workdir):
    t = WetTissue(workdir)
    for bad, message in [(dict(kappa=1.0), "unknown parameter"), (dict(zeta_cell=-1.0), "non-negative"),
                         (dict(temperature=0.1), "temperature"), (dict(frame="body"), "unknown frame"),
                         (dict(force_balance="ignore"), "unknown force_balance"), (dict(max_move=0.0), "max_move"),
                         (dict(solver_max_iter=0), "solver_max_iter"), (dict(solver_tolerance=0.0), "solver_tolerance")]:
        with pytest.raises(Exception, match=message):
            t.integrate("rel_velocity_wet", **bad)
    t.integrate("rel_velocity_wet")
    with pytest.raises(Exception, match="unknown type parameter"):
        t.wet.set_type_params(type=1, mu=1.0)
    with pytest.raises(Exception, match="does not exist"):
        t.wet.set_type_params(type=5, gamma=1.0)
    with pytest.raises(Exception, match="unknown friction mechanism"):
        t.wet.friction_forces("viscous")


def test_net_force_on_a_free_tissue(workdir):
    coef = {k: dict(c, gamma=0.0) for k, c in COEF.items()}
    t = WetTissue(workdir, coef=coef, active=True)
    t.forces()
    with pytest.raises(Exception, match="net force"):
        t.wet.solve_velocities()
    t.integrate("rel_velocity_wet", coef, frame="lab")
    t.forces()
    with pytest.raises(Exception, match="frame lab"):
        t.wet.solve_velocities()


def test_undamped_particles_are_rejected(workdir):
    # without dry friction, free boundary particles of an open tissue (not cells) are not damped
    t = Tissue(CELLS_FIXED / "fixed.input", (100, 100, 10), False, boundary=CELLS_FIXED / "fixed.boundary")
    cons = samos.Constrainer(t.sys)
    cons.add("plane")
    im = samos.IntegratorManager(t.sys, cons, t.pot, None, t.nlist)
    im.set_dt(0.01)
    im.add("rel_velocity_wet", gamma=0.0)
    t.sys.reset_forces()
    t.pot.compute()
    with pytest.raises(Exception, match="damped neither"):
        im.get("rel_velocity_wet").solve_velocities()
    wet = im.get("rel_velocity_wet")
    # dry friction of the boundary particles (type 1) damps them, but with only contact friction nothing
    # couples the interior cells to them: the interior translates freely and the net force on it is rejected
    wet.set_type_params(type=1, gamma=1.0)
    with pytest.raises(Exception, match="net force"):
        wet.solve_velocities()
    # vertex-edge friction couples the interior to the boundary through shared corners, which anchors it
    wet.set_type_params(type=2, zeta_vertex=0.5)
    v = wet.solve_velocities()
    assert np.all(np.isfinite(v)) and wet.diagnostics["gauges"] == 0
    # vertex-edge and shape friction alone do not damp all motions of cell centres
    coef = {k: dict(gamma=0.0, zeta_cell=0.0, zeta_vertex=1.0, eta_shape=1.0) for k in (1, 2)}
    w = WetTissue(workdir, coef=coef)
    w.forces()
    with pytest.raises(Exception, match="couples the translations"):
        w.wet.solve_velocities()


def test_max_move_rejects_the_step(workdir):
    t = WetTissue(workdir, wet=dict(max_move=1e-6))
    r0 = t.sys.positions.copy()
    with pytest.raises(Exception, match="max_move"):
        t.run(1)
    assert np.array_equal(t.sys.positions, r0)


def test_requires_a_mesh(workdir):
    write_cells(workdir / "cells.dat", *random_centres(10, L, L, 1))
    msg = samos.Messenger("messages.msg")
    sys = samos.System("cells.dat", samos.Box(L, L, 10.0), msg, periodic=True)
    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)
    cons = samos.Constrainer(sys)
    im = samos.IntegratorManager(sys, cons, None, None, nlist)
    im.set_dt(0.01)
    im.add("rel_velocity_wet")
    with pytest.raises(Exception, match="no cell mesh"):
        im.get("rel_velocity_wet").solve_velocities()
    with pytest.raises(Exception, match="has not been defined"):
        im.get("brownian_pos")
