"""Tests of rigid (ellipsoidal) particles: orientations, Brownian dynamics of spheres and ellipsoids
(fix brownian/sphere and brownian/asphere of LAMMPS), the Gay-Berne potential, polar and nematic
self propulsion along a body axis, and VTP output of ellipsoids.

Run with:  PYTHONPATH=python python -m pytest tests
"""

import gc
import json

import numpy as np
import pytest

import samos
from test_avm import read_vtp, polygons


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield tmp_path
    gc.collect()


# ----------------------------------------------------------------------------- quaternions (w, x, y, z)

def rotmat(q):
    """Rotation matrix (body -> lab; columns are the body axes) of a unit quaternion."""
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                     [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2, w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
                     w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2, w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2])


def from_rotvec(phi):
    angle = np.linalg.norm(phi)
    if angle == 0.0:
        return np.array([1.0, 0.0, 0.0, 0.0])
    return np.concatenate([[np.cos(angle / 2)], np.sin(angle / 2) * np.asarray(phi) / angle])


def random_quaternions(n, rng):
    q = rng.normal(size=(n, 4))
    return q / np.linalg.norm(q, axis=1)[:, None]


# ----------------------------------------------------------------------------- set up

class Setup:
    """System of particles with optional potential (pair and external) and one integrator."""

    def __init__(self, path, rcut=None, periodic=False, plane=False):
        self.msg = samos.Messenger("messages.msg")
        self.sys = samos.System(str(path), messenger=self.msg)
        self.nlist = samos.NeighbourList(self.sys, rcut=rcut or 3.0, pad=0.5)
        self.cons = samos.Constrainer(self.sys)
        if plane:
            self.cons.add("plane")
        self.pot = samos.Potential(self.sys)

    def integrate(self, name, dt=0.01, **params):
        has_pot = bool(self.pot.need_nlist) or self.external
        self.im = samos.IntegratorManager(self.sys, self.cons, self.pot if has_pot else None, None, self.nlist)
        self.im.set_dt(dt)
        self.im.add(name, **params)
        self.sim = samos.Simulation(self.sys, self.im, self.cons, self.pot if has_pot else None, None, self.nlist)

    external = False

    def run(self, steps):
        self.sim.run(steps - 1, verbose=False)     # run(k) performs k + 1 time steps


def free_particles(path, n, shape=(1.5, 1.0, 0.5), q=None, seed=1, box=200.0, director=None):
    rng = np.random.default_rng(seed)
    conf = samos.Configuration(box=(box, box, box))
    extra = {}
    if q is not None:
        extra["q"] = q
    if director is not None:
        extra["n"] = director
    conf.add_particles(rng.uniform(-1.0, 1.0, (n, 3)), shape=list(shape), **extra)
    conf.write(path)


# ----------------------------------------------------------------------------- orientations

def test_orientation_conventions(workdir):
    q = random_quaternions(3, np.random.default_rng(2))
    conf = samos.Configuration(box=(20, 20, 20))
    conf.add_particles([[0, 0, 0], [3, 0, 0], [6, 0, 0]], q=q, shape=[[1.5, 1.0, 0.5], [2.0, 1.0, 1.0], [1, 1, 1]])
    conf.write("c.json")
    s = Setup("c.json").sys
    for i in range(3):
        p = s.get_particle(i)
        R = rotmat(q[i])
        assert np.allclose(p.q, q[i])
        for k in range(3):
            assert np.allclose(p.axis(k), R[:, k])
        # director of a particle given only an orientation is its body x axis
        assert np.allclose(s.directors[i], R[:, 0])
    assert s.get_particle(0).is_ellipsoid and s.get_particle(0).shape == pytest.approx((1.5, 1.0, 0.5))
    assert np.allclose(s.orientations, q)
    # particles given only a director get the shortest rotation from the x axis to it
    conf = samos.Configuration(box=(20, 20, 20))
    conf.add_particles([[0, 0, 0], [3, 0, 0]], n=[[0, 1, 0], [-1, 0, 0]])
    conf.write("d.json")
    s = Setup("d.json").sys
    assert np.allclose(rotmat(s.orientations[0])[:, 0], [0, 1, 0])
    assert np.allclose(rotmat(s.orientations[1])[:, 0], [-1, 0, 0])
    assert not s.get_particle(0).is_ellipsoid


def test_json_round_trip_of_ellipsoids(workdir):
    rng = np.random.default_rng(3)
    q = random_quaternions(4, rng)
    conf = samos.Configuration(box=(20, 20, 20))
    conf.add_particles(rng.uniform(-5, 5, (4, 3)), q=q, shape=[2.0, 1.0, 0.5], n=[[0, 0, 1]] * 4)
    conf.add_particles([[8, 8, 8]])                        # a plain particle
    conf.write("c.json")
    s = Setup("c.json").sys
    assert np.allclose(s.directors[:4], [0, 0, 1])        # an explicit director is kept
    s.write_configuration("out.json")
    data = json.load(open("out.json"))
    for k, p in enumerate(data["particles"][:4]):
        assert np.allclose(p["shape"], [2.0, 1.0, 0.5])
        assert np.allclose(p["q"], q[k])
    assert "q" not in data["particles"][4] and "shape" not in data["particles"][4]
    s2 = Setup("out.json").sys
    assert np.allclose(s2.orientations, s.orientations) and np.allclose(s2.directors, s.directors)


@pytest.mark.parametrize("change, message", [
    ({"q": [0, 0, 0, 0]}, "q"),
    ({"q": [1, 0, 0]}, "q"),
    ({"shape": [1.0, -1.0, 1.0]}, "shape"),
    ({"shape": [1.0, 1.0]}, "shape"),
])
def test_invalid_orientation_and_shape(workdir, change, message):
    p = {"id": 0, "r": [0.0, 0.0, 0.0]}
    p.update(change)
    json.dump({"format": "samos", "schema_version": 1, "box": {"lengths": [10.0, 10.0, 10.0]}, "particles": [p]},
              open("bad.json", "w"))
    with pytest.raises(Exception, match=message):
        samos.System("bad.json", messenger=samos.Messenger("messages.msg"))


# ----------------------------------------------------------------------------- Gay-Berne potential

def gay_berne_reference(r12, q1, s1, e1, q2, s2, e2, eps=1.0, sigma=1.0, gamma=1.0, upsilon=1.0, mu=2.0):
    """Gay-Berne energy written directly from the LAMMPS documentation (A = rotation matrix lab -> body)."""
    A1, A2 = rotmat(q1).T, rotmat(q2).T
    S1, S2 = np.diag(s1), np.diag(s2)
    E1, E2 = np.diag(np.asarray(e1) ** (-1 / mu)), np.diag(np.asarray(e2) ** (-1 / mu))
    G12 = A1.T @ S1 @ S1 @ A1 + A2.T @ S2 @ S2 @ A2
    B12 = A1.T @ E1 @ A1 + A2.T @ E2 @ A2
    r = np.linalg.norm(r12)
    rh = r12 / r
    h12 = r - (0.5 * rh @ np.linalg.solve(G12, rh)) ** -0.5
    rho = sigma / (h12 + gamma * sigma)
    U_r = 4 * eps * (rho ** 12 - rho ** 6)
    s = lambda a: (a[0] * a[1] + a[2] ** 2) * np.sqrt(a[0] * a[1])
    eta = (2 * s(s1) * s(s2) / np.linalg.det(G12)) ** (upsilon / 2)
    chi = (2 * rh @ np.linalg.solve(B12, rh)) ** mu
    return U_r * eta * chi


class Pair:
    """Two particles interacting with the Gay-Berne potential."""

    def __init__(self, s1, s2, e1, e2, **gb):
        conf = samos.Configuration(box=(50, 50, 50))
        conf.add_particles([[0, 0, 0], [3, 0, 0]], type=[1, 2], shape=[list(s1), list(s2)])
        conf.write("pair.json")
        self.t = Setup("pair.json", rcut=9.0)
        self.t.pot.add_pair("gay_berne", self.t.nlist, rcut=8.0, **gb)
        for typ, e in ((1, e1), (2, e2)):
            self.t.pot.set_pair_type_params("gay_berne", type=typ, epsilon_a=e[0], epsilon_b=e[1], epsilon_c=e[2])

    def __call__(self, x, q):
        s = self.t.sys
        s.positions = np.ascontiguousarray(x)
        s.orientations = np.ascontiguousarray(q)
        self.t.nlist.build()
        s.reset_forces()
        s.reset_torques()
        self.t.pot.compute()
        return self.t.pot.pair_energy("gay_berne"), s.forces.copy(), s.torques.copy()


def gb_configurations(rng, n):
    """Random separations and orientations with moderate energies."""
    out = []
    while len(out) < n:
        x = np.zeros((2, 3))
        x[1] = rng.normal(size=3)
        x[1] *= rng.uniform(2.0, 4.0) / np.linalg.norm(x[1])
        out.append((x, random_quaternions(2, rng)))
    return out


GB_CASES = [
    dict(s1=(1.5, 0.8, 0.5), s2=(1.0, 1.2, 0.6), e1=(1.0, 2.0, 0.4), e2=(1.5, 0.7, 1.0), gb={}),
    dict(s1=(1.5, 0.5, 0.5), s2=(1.5, 0.5, 0.5), e1=(0.2, 1.0, 1.0), e2=(0.2, 1.0, 1.0),
         gb=dict(epsilon=0.7, sigma=1.2, gamma=1.5, upsilon=2.0, mu=1.0)),
    dict(s1=(1.0, 1.0, 1.0), s2=(2.0, 0.6, 0.6), e1=(1.0, 1.0, 1.0), e2=(1.0, 1.0, 0.5), gb={}),
]


@pytest.mark.parametrize("case", GB_CASES)
def test_gay_berne_energy_forces_and_torques(workdir, case):
    gb = case["gb"]
    pair = Pair(case["s1"], case["s2"], case["e1"], case["e2"], **gb)
    rng = np.random.default_rng(7)
    ref_kw = {("eps" if k == "epsilon" else k): v for k, v in gb.items()}
    tested = 0
    for x, q in gb_configurations(rng, 40):
        E, F, T = pair(x, q)
        Eref = gay_berne_reference(x[1] - x[0], q[0], case["s1"], case["e1"], q[1], case["s2"], case["e2"], **ref_kw)
        if not np.isfinite(Eref) or abs(Eref) > 50.0:
            continue
        tested += 1
        assert E == pytest.approx(Eref, rel=1e-10, abs=1e-12)
        scale = max(1.0, np.abs(F).max(), np.abs(T).max())
        # Newton's third law and conservation of angular momentum
        assert np.allclose(F[0], -F[1], atol=1e-12 * scale)
        L = T[0] + T[1] + np.cross(x[0], F[0]) + np.cross(x[1], F[1])
        assert np.allclose(L, 0.0, atol=1e-10 * scale)
        # forces and torques are derivatives of the energy (finite differences)
        h = 1e-6
        for k in range(3):
            xp, xm = x.copy(), x.copy()
            xp[1, k] += h
            xm[1, k] -= h
            assert -(pair(xp, q)[0] - pair(xm, q)[0]) / (2 * h) == pytest.approx(F[1, k], abs=1e-6 * scale)
        for i in range(2):
            for k in range(3):
                phi = np.zeros(3)
                phi[k] = h
                qp, qm = q.copy(), q.copy()
                qp[i] = qmul(from_rotvec(phi), q[i])
                qm[i] = qmul(from_rotvec(-phi), q[i])
                assert -(pair(x, qp)[0] - pair(x, qm)[0]) / (2 * h) == pytest.approx(T[i, k], abs=1e-6 * scale)
    assert tested >= 20


def test_gay_berne_sphere_limit_is_lennard_jones(workdir):
    pair = Pair((0.5, 0.5, 0.5), (0.5, 0.5, 0.5), (1, 1, 1), (1, 1, 1), epsilon=2.0, sigma=1.1)
    q = random_quaternions(2, np.random.default_rng(1))
    for r in (1.0, 1.3, 2.5):
        E, F, T = pair(np.array([[0, 0, 0], [r, 0, 0]], dtype=float), q)
        lj = 4 * 2.0 * ((1.1 / r) ** 12 - (1.1 / r) ** 6)
        assert E == pytest.approx(lj, rel=1e-12)
        assert F[1, 0] == pytest.approx(4 * 2.0 * (12 * 1.1 ** 12 / r ** 13 - 6 * 1.1 ** 6 / r ** 7), rel=1e-12)
        assert np.allclose(T, 0.0)
    # spheres of radius 1 with an anisotropic well depth use the Gay-Berne form: contact at 2 a, eta = 1 and
    # chi = epsilon_k for the separation along body axis k
    pair = Pair((1.0, 1.0, 1.0), (1.0, 1.0, 1.0), (1, 1, 2), (1, 1, 2), gamma=1.0)
    ident = np.array([[1, 0, 0, 0], [1, 0, 0, 0]], dtype=float)
    rho = 1.0 / (3.0 - 2.0 + 1.0)
    for direction, chi in (([0, 3.0, 0], 1.0), ([0, 0, 3.0], 2.0)):
        E, _, _ = pair(np.array([[0, 0, 0], direction]), ident)
        assert E == pytest.approx(4 * (rho ** 12 - rho ** 6) * chi, rel=1e-12)


def test_gay_berne_side_by_side_and_end_to_end(workdir):
    """Long axis along body x: weak end-to-end wells (epsilon_a < 1) are shallower than side-by-side ones."""
    shape, wells = (1.5, 0.5, 0.5), (0.2, 1.0, 1.0)
    pair = Pair(shape, shape, wells, wells)
    ident = np.array([[1, 0, 0, 0], [1, 0, 0, 0]], dtype=float)
    side = min(pair(np.array([[0, 0, 0], [0, d, 0]]), ident)[0] for d in np.linspace(0.8, 2.5, 200))
    end = min(pair(np.array([[0, 0, 0], [d, 0, 0]]), ident)[0] for d in np.linspace(2.5, 4.5, 200))
    assert side < 4 * end < 0.0


def test_gay_berne_parameters(workdir):
    free_particles("c.json", 2)
    t = Setup("c.json")
    with pytest.raises(Exception, match="Unknown parameter"):
        t.pot.add_pair("gay_berne", t.nlist, epsilon=1.0, kappa=3.0)
    with pytest.raises(Exception, match="positive"):
        t.pot.add_pair("gay_berne", t.nlist, upsilon=-1.0)
    t.pot.add_pair("gay_berne", t.nlist, rcut=2.5)
    with pytest.raises(Exception, match="does not exist"):
        t.pot.set_pair_params("gay_berne", type_1=1, type_2=3, epsilon=2.0)
    with pytest.raises(Exception, match="Unknown parameter"):
        t.pot.set_pair_params("gay_berne", type_1=1, type_2=1, epsilon_a=2.0)
    with pytest.raises(Exception, match="Unknown parameter"):
        t.pot.set_pair_type_params("gay_berne", type=1, sigma=2.0)


# ----------------------------------------------------------------------------- Brownian dynamics

def body_displacements(r0, r1, q):
    return np.einsum("nji,nj->ni", np.array([rotmat(qq) for qq in q]), r1 - r0)


@pytest.mark.parametrize("rng", ["gaussian", "uniform"])
def test_brownian_sphere_diffusion(workdir, rng):
    N, dt, steps = 3000, 0.01, 100
    free_particles("c.json", N)
    t = Setup("c.json")
    t.integrate("brownian_sphere", dt=dt, seed=3, temperature=1.0, gamma_t=2.0, gamma_r=4.0, rng=rng)
    r0, n0 = t.sys.positions.copy(), t.sys.directors.copy()
    t.run(steps)
    time = steps * dt
    msd = np.mean((t.sys.positions - r0) ** 2, axis=0) / (2 * time)
    assert np.allclose(msd, 0.5, rtol=0.07)
    assert np.mean(np.sum(t.sys.directors * n0, axis=1)) == pytest.approx(np.exp(-2 * 0.25 * time), abs=0.03)
    assert np.allclose(np.linalg.norm(t.sys.orientations, axis=1), 1.0)
    # the director stays the body x axis
    assert np.allclose(t.sys.directors, [rotmat(q)[:, 0] for q in t.sys.orientations], atol=1e-10)


@pytest.mark.parametrize("rng", ["gaussian", "uniform"])
def test_brownian_asphere_anisotropic_translation(workdir, rng):
    """Frozen rotations: the diffusion constants along the body axes are T/gamma_t_eigen."""
    N, dt, steps = 3000, 0.01, 100
    q = random_quaternions(N, np.random.default_rng(4))
    free_particles("c.json", N, q=q)
    t = Setup("c.json")
    t.integrate("brownian_asphere", dt=dt, seed=5, temperature=0.5, gamma_t_eigen=[1, 2, 4],
                gamma_r_eigen=[np.inf, np.inf, np.inf], rng=rng)
    r0 = t.sys.positions.copy()
    t.run(steps)
    assert np.allclose(t.sys.orientations, q)
    d = body_displacements(r0, t.sys.positions, q)
    time = steps * dt
    assert np.allclose(np.mean(d ** 2, axis=0) / (2 * time), [0.5, 0.25, 0.125], rtol=0.07)
    assert abs(np.mean(d[:, 0] * d[:, 1])) / (2 * time) < 0.02


@pytest.mark.parametrize("gamma_r, decay", [([4.0, 4.0, 4.0], 0.5), ([np.inf, 2.0, 4.0], 0.75), ([1.0, np.inf, np.inf], 0.0)])
def test_brownian_asphere_rotational_diffusion(workdir, gamma_r, decay):
    """<e_x(t).e_x(0)> = exp(-(D_y + D_z) t) for the body x axis (the dipole)."""
    N, dt, steps = 3000, 0.01, 100
    free_particles("c.json", N, q=random_quaternions(N, np.random.default_rng(6)))
    t = Setup("c.json")
    t.integrate("brownian_asphere", dt=dt, seed=7, temperature=1.0, gamma_t_eigen=[1, 1, 1], gamma_r_eigen=gamma_r)
    n0 = t.sys.directors.copy()
    t.run(steps)
    c = np.mean(np.sum(t.sys.directors * n0, axis=1))
    assert c == pytest.approx(np.exp(-decay * steps * dt), abs=0.03)
    assert np.allclose(t.sys.directors, [rotmat(q)[:, 0] for q in t.sys.orientations], atol=1e-10)


@pytest.mark.parametrize("integrator, params", [
    ("brownian_sphere", dict(gamma_r=2.0, planar_rotation=True)),
    ("brownian_asphere", dict(gamma_t_eigen=[1, 1, np.inf], gamma_r_eigen=[np.inf, np.inf, 2.0])),
])
def test_planar_rotation(workdir, integrator, params):
    """Rotations about the z axis only: the director stays in the plane and <n(t).n(0)> = exp(-D_r t)."""
    N, dt, steps = 3000, 0.01, 100
    theta = np.random.default_rng(8).uniform(0, 2 * np.pi, N)
    q = np.column_stack([np.cos(theta / 2), np.zeros(N), np.zeros(N), np.sin(theta / 2)])
    free_particles("c.json", N, q=q)
    t = Setup("c.json")
    t.integrate(integrator, dt=dt, seed=9, temperature=1.0, **params)
    n0 = t.sys.directors.copy()
    t.run(steps)
    n = t.sys.directors
    assert np.allclose(n[:, 2], 0.0, atol=1e-12)
    assert np.allclose(t.sys.orientations[:, 1:3], 0.0, atol=1e-12)
    assert np.mean(np.sum(n * n0, axis=1)) == pytest.approx(np.exp(-0.5 * steps * dt), abs=0.03)


def test_brownian_on_a_plane_with_constraint(workdir):
    N = 500
    rng = np.random.default_rng(10)
    theta = rng.uniform(0, 2 * np.pi, N)
    conf = samos.Configuration(box=(100, 100, 10), periodic=True)
    conf.add_particles(np.column_stack([rng.uniform(-40, 40, (N, 2)), np.zeros(N)]), shape=[1.5, 0.5, 0.5],
                       q=np.column_stack([np.cos(theta / 2), np.zeros(N), np.zeros(N), np.sin(theta / 2)]))
    conf.write("c.json")
    t = Setup("c.json", plane=True)
    t.integrate("brownian_sphere", dt=0.01, seed=1, temperature=1.0, gamma_t=1.0, gamma_r=1.0)
    t.run(100)
    q = t.sys.orientations
    assert np.allclose(t.sys.positions[:, 2], 0.0) and np.allclose(t.sys.directors[:, 2], 0.0, atol=1e-10)
    # the orientation follows the constrained director
    assert np.allclose(t.sys.directors, [rotmat(qq)[:, 0] for qq in q], atol=1e-10)


def test_brownian_drift_without_noise(workdir):
    """rng none: the displacement is F/gamma dt (forces from polar self propulsion)."""
    N, dt, steps = 50, 0.01, 50
    q = random_quaternions(N, np.random.default_rng(11))
    for integrator, params, axis, speed in [
        ("brownian_asphere", dict(gamma_t_eigen=[2, 4, 8], gamma_r_eigen=[1, 1, 1]), "x", 0.5),
        ("brownian_asphere", dict(gamma_t_eigen=[2, 4, 8], gamma_r_eigen=[1, 1, 1]), "z", 0.125),
        ("brownian_sphere", dict(gamma_t=4.0, gamma_r=1.0), "y", 0.25),
        ("brownian_pos", dict(gamma_t=4.0), "director", 0.25),
    ]:
        free_particles("c.json", N, q=q)
        t = Setup("c.json")
        t.pot.add_external("self_propulsion", alpha=1.0, axis=axis)
        t.external = True
        t.integrate(integrator, dt=dt, seed=1, temperature=1.0, rng="none", **params)
        r0 = t.sys.positions.copy()
        t.run(steps)
        k = {"x": 0, "y": 1, "z": 2, "director": 0}[axis]
        expected = np.array([rotmat(qq)[:, k] for qq in q]) * speed * steps * dt
        assert np.allclose(t.sys.positions - r0, expected, atol=1e-10), integrator
        assert np.allclose(t.sys.orientations, q)
        del t
        gc.collect()


def test_brownian_parameters(workdir):
    free_particles("c.json", 2)
    t = Setup("c.json")
    with pytest.raises(Exception, match="gamma_t_eigen"):
        t.integrate("brownian_asphere", seed=1, temperature=1.0, gamma_t_eigen=[1, 2])
    with pytest.raises(Exception):
        t.integrate("brownian_sphere", seed=1, temperature=1.0, gamma_t=-1.0)
    with pytest.raises(Exception):
        t.integrate("brownian_sphere", seed=1, temperature=1.0, rng="normal")
    with pytest.raises(Exception):
        t.integrate("brownian_pos", seed=1, temperature=1.0, mu=1.0, gamma_t=1.0)


# ----------------------------------------------------------------------------- activity

@pytest.mark.parametrize("axis, flip_axis", [("x", 2), ("z", 0), ("director", None)])
def test_nematic_self_propulsion(workdir, axis, flip_axis):
    """Reversals with rate 1/tau: <e(t).e(0)> = exp(-2 t/tau); reversals are rotations by pi that keep the shape."""
    N, dt, steps, tau = 10000, 0.01, 100, 1.0
    q = random_quaternions(N, np.random.default_rng(12))
    free_particles("c.json", N, q=q)
    t = Setup("c.json")
    t.pot.add_external("self_propulsion", alpha=1.0, axis=axis, nematic=True, tau=tau, seed=4)
    t.external = True
    t.integrate("brownian_asphere", dt=dt, seed=1, temperature=1.0, rng="none", gamma_t_eigen=[1, 1, 1],
                gamma_r_eigen=[np.inf] * 3)
    k = {"x": 0, "z": 2, "director": 0}[axis]
    e0 = np.array([rotmat(qq)[:, k] for qq in q])
    t.run(steps)
    R = np.array([rotmat(qq) for qq in t.sys.orientations])
    e = R[:, :, k]
    signs = np.sum(e * e0, axis=1)
    assert np.allclose(np.abs(signs), 1.0)                         # only reversals
    # exactly (1 - 2 dt/tau)^steps ~ exp(-2 t/tau); the standard error is 0.01
    assert np.mean(signs) == pytest.approx((1 - 2 * dt / tau) ** steps, abs=0.04)
    if flip_axis is not None:
        f0 = np.array([rotmat(qq)[:, flip_axis] for qq in q])
        assert np.allclose(np.abs(np.sum(R[:, :, flip_axis] * f0, axis=1)), 1.0)
        assert np.allclose(np.sum(R[:, :, flip_axis] * f0, axis=1), 1.0)   # the rotation axis is unchanged
    # the shape tensor is unchanged by reversals
    S = np.diag([1.5 ** 2, 1.0, 0.25])
    G0 = np.array([rotmat(qq) @ S @ rotmat(qq).T for qq in q])
    assert np.allclose(np.einsum("nij,jk,nlk->nil", R, S, R), G0)
    # the director (dipole, body x) is reversed with the particle
    assert np.allclose(t.sys.directors, R[:, :, 0], atol=1e-10)


def test_nematic_reversals_once_per_step(workdir):
    """Computing forces more than once in a time step must not change the reversal rate (dt/tau per step)."""
    N = 4000
    free_particles("c.json", N)
    t = Setup("c.json")
    t.pot.add_external("self_propulsion", alpha=1.0, axis="x", nematic=True, tau=0.5, seed=3)
    t.external = True
    t.integrate("brownian_asphere", dt=0.1, seed=1, temperature=0.0, rng="none")
    n0 = t.sys.directors.copy()
    for _ in range(5):
        t.pot.compute()
    flipped = np.mean(np.sum(t.sys.directors * n0, axis=1) < 0)
    assert flipped == pytest.approx(0.2, abs=0.025)


def test_self_propulsion_parameters(workdir):
    free_particles("c.json", 2)
    t = Setup("c.json")
    with pytest.raises(Exception, match="axis"):
        t.pot.add_external("self_propulsion", alpha=1.0, axis="w")
    with pytest.raises(Exception, match="tau"):
        t.pot.add_external("self_propulsion", alpha=1.0, nematic=True)
    with pytest.raises(Exception, match="tau"):
        t.pot.add_external("self_propulsion", alpha=1.0, tau=1.0)
    with pytest.raises(Exception, match="Unknown parameter"):
        t.pot.add_external("self_propulsion", alpha=1.0, v0=1.0)


# ----------------------------------------------------------------------------- VTP output

def test_vtp_output_of_ellipsoids(workdir):
    rng = np.random.default_rng(13)
    N = 6
    q = random_quaternions(N, rng)
    conf = samos.Configuration(box=(40, 40, 40))
    shapes = rng.uniform(0.4, 2.0, (N, 3))
    conf.add_particles(rng.uniform(-10, 10, (N, 3)), q=q, shape=shapes)
    conf.add_particles([[15, 15, 15]], radius=0.7)                 # a sphere
    conf.write("c.json")
    t = Setup("c.json")
    t.integrate("brownian_asphere", seed=1, temperature=0.0, rng="none")
    t.sim.add_dump(samos.Dump(t.sys, "ell", t.nlist, type="vtp", freq=10, ellipsoids=True, resolution=12))
    t.sim.add_dump(samos.Dump(t.sys, "pts", t.nlist, type="vtp", freq=10))
    t.run(1)
    gc.collect()

    pts = read_vtp(workdir / "pts_0000000000.vtp")
    assert pts["npoints"] == N + 1
    assert np.allclose(pts["point"]["Orientation"][:N], q)
    assert np.allclose(pts["point"]["Semiaxes"][:N], shapes)
    assert np.allclose(pts["point"]["Semiaxes"][N], 0.7)
    T = pts["point"]["ShapeTensor"].reshape(-1, 3, 3)
    for i in range(N):
        assert np.allclose(T[i], rotmat(q[i]) @ np.diag(shapes[i]) @ rotmat(q[i]).T)

    ell = read_vtp(workdir / "ell_0000000000.vtp")
    per = 2 + 12 * 5                                                # poles and 5 rings of 12 points
    assert ell["npoints"] == (N + 1) * per
    assert ell["npolys"] == (N + 1) * 12 * 6
    ids = ell["point"]["Id"].astype(int)
    centres = t.sys.positions
    for i in range(N + 1):
        x = ell["points"][ids == i] - centres[i]
        a = shapes[i] if i < N else np.full(3, 0.7)
        R = rotmat(q[i]) if i < N else rotmat(t.sys.orientations[i])
        body = x @ R
        assert np.allclose(np.sum((body / a) ** 2, axis=1), 1.0)
    # polygons are oriented outwards and close the surface (every edge is shared by two polygons)
    edges = {}
    for poly in polygons(ell):
        for a, b in zip(poly, np.roll(poly, -1)):
            edges[(a, b)] = edges.get((a, b), 0) + 1
        c = ell["points"][poly].mean(axis=0)
        n = np.cross(ell["points"][poly[1]] - ell["points"][poly[0]], ell["points"][poly[2]] - ell["points"][poly[0]])
        assert n @ (c - centres[ids[poly[0]]]) > 0
    assert all(v == 1 and edges.get((b, a)) == 1 for (a, b), v in edges.items())


def test_vtp_ellipsoids_readable_by_vtk(workdir):
    vtk = pytest.importorskip("vtk")
    free_particles("c.json", 3, q=random_quaternions(3, np.random.default_rng(1)))
    t = Setup("c.json")
    t.integrate("brownian_asphere", seed=1, temperature=0.0, rng="none")
    t.sim.add_dump(samos.Dump(t.sys, "ell", t.nlist, type="vtp", freq=10, ellipsoids=True))
    t.run(1)
    gc.collect()
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(workdir / "ell_0000000000.vtp"))
    reader.Update()
    assert reader.GetErrorCode() == 0
    assert reader.GetOutput().GetNumberOfPolys() == read_vtp(workdir / "ell_0000000000.vtp")["npolys"]


def test_vtp_ellipsoid_options(workdir):
    free_particles("c.json", 2)
    t = Setup("c.json")
    with pytest.raises(Exception, match="VTP"):
        samos.Dump(t.sys, "x", t.nlist, type="json", ellipsoids=True)
    with pytest.raises(Exception, match="resolution"):
        samos.Dump(t.sys, "x", t.nlist, type="vtp", resolution=8)
    with pytest.raises(Exception, match="resolution"):
        samos.Dump(t.sys, "x", t.nlist, type="vtp", ellipsoids=True, resolution=2)


# ----------------------------------------------------------------------------- example

def load_example(name):
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "configurations" / "active_ellipsoids" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    example = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(example)
    return example


def test_active_ellipsoids_example(workdir):
    example = load_example("active_ellipsoids")
    for nematic in (False, True):
        out = workdir / ("nematic" if nematic else "polar")
        history, L = example.run(n=60, phi=0.3, steps=400, dump_freq=200, nematic=nematic, tau=1.0,
                                 outdir=str(out), verbose=False)
        assert history.shape == (2, 3)
        final = json.load(open(out / "final.json"))
        assert len(final["particles"]) == 60 and all("q" in p and "shape" in p for p in final["particles"])
        r = np.array([p["r"] for p in final["particles"]])
        assert np.all(np.isfinite(r)) and np.allclose(r[:, 2], 0.0)
        assert (out / "ellipsoids_0000000200.vtp").exists()


def test_ellipsoid_contact_function():
    """Perram-Wertheim contact function of the 3D example: F = 1 at contact, F < 1 for overlaps."""
    ex = load_example("active_ellipsoids_3d")
    a, b = 1.5, 0.5
    ident = np.array([1.0, 0.0, 0.0, 0.0])
    about_z = np.array([np.cos(np.pi / 4), 0.0, 0.0, np.sin(np.pi / 4)])      # long axis along y
    M = lambda q: ex.shape_matrices(ex.rotation_matrices(q), [a, b, b])[0]
    for q2, direction, contact in [(ident, [0, 1, 0], 2 * b),        # side by side
                                   (ident, [1, 0, 0], 2 * a),        # end to end
                                   (about_z, [1, 0, 0], a + b),      # T: tip of 1 against the side of 2
                                   (about_z, [0, 0, 1], 2 * b)]:     # crossed, stacked along z
        d = np.asarray(direction, dtype=float)
        assert ex.contact_function(contact * d, M(ident), M(q2)) == pytest.approx(1.0, rel=1e-9)
        assert ex.contact_function(0.99 * contact * d, M(ident), M(q2)) < 1.0
        assert ex.contact_function(1.01 * contact * d, M(ident), M(q2)) > 1.0
    # sqrt(F) is the factor by which the ellipsoids have to be scaled to touch, for any orientations
    rng = np.random.default_rng(3)
    for _ in range(20):
        q = random_quaternions(2, rng)
        d = rng.normal(size=3) * 2.0
        F = ex.contact_function(d, M(q[0]), M(q[1]))
        s = np.sqrt(F)
        Ms = lambda qq: ex.shape_matrices(ex.rotation_matrices(qq), [s * a, s * b, s * b])[0]
        assert ex.contact_function(d, Ms(q[0]), Ms(q[1])) == pytest.approx(1.0, rel=1e-8)
        # brute force: points of the touching ellipsoids come no closer than their surfaces allow
        u = rng.normal(size=(4000, 3))
        u /= np.linalg.norm(u, axis=1)[:, None]
        R = ex.rotation_matrices(q)
        surface = (u * np.array([a, b, b]) * 0.999 * s) @ R[0].T          # slightly shrunk ellipsoid 1
        inside_2 = np.sum(((surface - d) @ R[1] / (np.array([a, b, b]) * s)) ** 2, axis=1)
        assert inside_2.min() > 1.0


def test_active_ellipsoids_3d_example(workdir):
    ex = load_example("active_ellipsoids_3d")
    for nematic in (False, True):
        out = workdir / ("nematic" if nematic else "polar")
        history, L = ex.run(n=80, phi=0.2, steps=400, dump_freq=200, nematic=nematic, tau=1.0,
                            outdir=str(out), verbose=False)
        assert history.shape == (2, 3)
        for name in ("initial", "final"):
            conf = json.load(open(out / f"{name}.json"))
            assert conf["box"]["periodic"] and np.allclose(conf["box"]["lengths"], L)
            r = np.array([p["r"] for p in conf["particles"]])
            q = np.array([p["q"] for p in conf["particles"]])
            assert len(r) == 80 and np.all(np.isfinite(r))
            # no overlaps at the start (with a margin) or after the run
            assert ex.overlapping_pairs(r, q, [1.5, 0.5, 0.5], L, scale=1.04 if name == "initial" else 1.0) == []
        assert np.ptp(r[:, 2]) > 2.0                                    # three dimensional
        vtp = read_vtp(out / "ellipsoids_0000000200.vtp")
        assert vtp["npoints"] == 80 * (2 + 8 * 3)
