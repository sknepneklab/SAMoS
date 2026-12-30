"""Forces, torques, bonds, constraints and cell lists checked against the energy or an exact result."""

import json

import numpy as np
import pytest

import samos


@pytest.fixture
def msg(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return samos.Messenger("messages.msg")


def make(msg, r, n=None, types=None, bond=False, box=(40.0, 40.0, 40.0), rcut=6.0, periodic=True, **particles):
    r = np.asarray(r, float)
    c = samos.Configuration(box=box, periodic=periodic)
    c.add_particles(r, n=np.tile([1.0, 0, 0], (len(r), 1)) if n is None else np.asarray(n, float), type=1 if types is None else types, **particles)
    if bond:
        c.add_bonds(np.array([[0, 1]]))
    c.write("c.json")
    s = samos.System("c.json", messenger=msg)
    return s, samos.NeighbourList(s, rcut=rcut, pad=0.5)


def check_forces(msg, r, setup, energy, h=1e-5, rtol=1e-5, **kw):
    """Forces are minus the numerical gradient of the energy."""
    r = np.asarray(r, float)

    def compute(x):
        s, nl = make(msg, x, **kw)
        p = samos.Potential(s)
        setup(p, nl)
        s.reset_forces()
        s.reset_torques()
        p.compute()
        return energy(p), np.array(s.forces)

    f = compute(r)[1]
    grad = np.zeros_like(r)
    for i in np.ndindex(r.shape):
        d = np.zeros_like(r)
        d[i] = h
        grad[i] = (compute(r + d)[0] - compute(r - d)[0]) / (2 * h)
    assert np.abs(f).max() > 1e-3
    np.testing.assert_allclose(f, -grad, atol=rtol * np.abs(f).max(), rtol=0)
    np.testing.assert_allclose(f.sum(axis=0), 0, atol=1e-9 * np.abs(f).max())


DIRECTION = np.array([0.6, 0.64, 0.48])      # a unit vector


@pytest.mark.parametrize("sigma", [0.5, 1.0, 2.0])
@pytest.mark.parametrize("name, args", [
    ("lj", dict(epsilon=1.3, rcut=5.0)), ("lj", dict(epsilon=1.3, WCA=True)),
    ("coulomb", dict(alpha=1.5)), ("coulomb", dict(alpha=-1.5)),
])
def test_pair_forces(msg, name, args, sigma):
    for distance in (0.95, 1.1):
        check_forces(msg, [[0, 0, 0], distance * sigma * DIRECTION], lambda p, nl: p.add_pair(name, nl, sigma=sigma, **args), lambda p: p.pair_energy(name))


@pytest.mark.parametrize("sigma", [1.0, 1.5])
def test_lj_forces_for_pairs_of_types(msg, sigma):
    def setup(p, nl):
        p.add_pair("lj", nl, epsilon=1.0, sigma=1.0, rcut=3.0)
        p.set_pair_params("lj", type_1=1, type_2=2, epsilon=0.7, sigma=sigma, rcut=3.0)
    check_forces(msg, [[0, 0, 0], 1.1 * sigma * DIRECTION], setup, lambda p: p.pair_energy("lj"), types=[1, 2])


@pytest.mark.parametrize("sigma", [1.0, 1.4])
def test_ljrod_forces(msg, sigma):
    n = [[1, 0, 0], [0, 1, 0]]
    check_forces(msg, [[0, 0, 0], [0.05, 0.07, 1.1 * sigma]], lambda p, nl: p.add_pair("ljrod", nl, epsilon=1.0, sigma=sigma, rcut=4.0),
                 lambda p: p.pair_energy("ljrod"), n=n, length=np.array([2.0, 2.0]))


@pytest.mark.parametrize("name, args", [("rod", dict(k=10.0)), ("ljrod", dict(epsilon=1.0, sigma=1.0, WCA=True))])
@pytest.mark.parametrize("way", [1, -1])
def test_parallel_rods_of_different_length(msg, name, args, way):
    """A short rod next to a long one feels the same force wherever it lies along it."""
    long, short = 5.0, 1.0
    for along in (-3.2, -1.7, -0.4, 0.0, 0.2, 1.1, 2.0, 2.9, 3.2):
        s, nl = make(msg, [[0, 0, 0], [along, 0.9, 0]], n=[[1, 0, 0], [way, 0, 0]], length=np.array([long, short]))
        p = samos.Potential(s)
        p.add_pair(name, nl, **args)
        s.reset_forces()
        s.reset_torques()
        p.compute()
        gap = max(0.0, abs(along) - 0.5 * (long + short))
        r = np.hypot(gap, 0.9)
        expected = {"rod": 10.0 * (2.0 - r), "ljrod": 48 * (r**-13 - 0.5 * r**-7)}[name]
        np.testing.assert_allclose(np.linalg.norm(np.array(s.forces)[1]), expected, rtol=1e-9)
        np.testing.assert_allclose(np.array(s.forces)[1, 1], expected * 0.9 / r, rtol=1e-9)


@pytest.mark.parametrize("name, args", [("rod", dict(k=10.0)), ("ljrod", dict(epsilon=1.0, sigma=1.0, WCA=True))])
@pytest.mark.parametrize("method", ["baoab", "spv", "bbk"])
def test_rods_turn_alike_with_every_integrator(msg, name, args, method):
    """In the first step the torque on a rod is the same, whether langevin moves the rods or brownian_pos."""
    def turned(integrator, **params):
        s, nl = make(msg, [[0, 0, 0], [1.5, 0.95, 0]], n=[[1, 0, 0], [np.cos(0.3), np.sin(0.3), 0]], length=np.array([4.0, 2.0]))
        p = samos.Potential(s)
        p.add_pair(name, nl, **args)
        c = samos.Constrainer(s)
        c.add("plane")
        i = samos.IntegratorManager(s, c, potential=p, nlist=nl)
        i.set_dt(1e-4)
        i.add(integrator, **params)
        i.add("brownian_align", nu=0.0, mur=2.0, seed=1)
        samos.Simulation(s, i, c, potential=p, nlist=nl).run(0)
        n = np.array(s.directors)
        return np.arctan2(n[:, 1], n[:, 0]) - [0, 0.3]
    expected = turned("brownian_pos", mu=1.0, temperature=0.0, seed=1)
    assert np.abs(expected).min() > 1e-5
    np.testing.assert_allclose(turned("langevin", gamma=1.0, seed=1, method=method), expected, rtol=1e-9)


def test_fene(msg):
    k, r0, r = 30.0, 1.5, 1.2
    add = lambda p, nl: p.add_bond("fene", k=k, r0=r0)
    check_forces(msg, [[0, 0, 0], r * DIRECTION], add, lambda p: p.bond_energy("fene"), bond=True)
    s, nl = make(msg, [[0, 0, 0], r * DIRECTION], bond=True)
    p = samos.Potential(s)
    add(p, nl)
    s.reset_forces()
    p.compute()
    assert p.bond_energy("fene") == pytest.approx(-0.5 * k * r0**2 * np.log(1 - (r / r0)**2))
    np.testing.assert_allclose(s.forces[1], -k * r / (1 - (r / r0)**2) * DIRECTION)      # pulls the two together
    s, nl = make(msg, [[0, 0, 0], 1.6 * DIRECTION], bond=True)
    p = samos.Potential(s)
    add(p, nl)
    with pytest.raises(RuntimeError, match="longer than r0"):
        p.compute()


@pytest.mark.parametrize("name, power", [("polar", 1), ("nematic", 2)])
def test_aligner_strength_does_not_depend_on_how_it_is_set(msg, name, power):
    a, J = 0.4, 1.7
    for per_pair in (False, True):
        s, nl = make(msg, [[0, 0, 0], [1, 0, 0]], n=[[1, 0, 0], [np.cos(a), np.sin(a), 0]])
        al = samos.Aligner(s)
        al.add_pair(name, nl, J=1.0 if per_pair else J, rcut=2.0)
        if per_pair:
            al.set_pair_params(name, type_1=1, type_2=1, J=J, rcut=2.0)
        s.reset_torques()
        al.compute()
        np.testing.assert_allclose(s.torques[:, 2], [J * np.sin(power * a), -J * np.sin(power * a)])


@pytest.mark.parametrize("axis", [0, 1, 2])
@pytest.mark.parametrize("length", [4.0, 5.5, 7.0, 7.6, 10.0])
def test_pairs_are_counted_once(msg, axis, length):
    """With rcut + pad = 2.5, the box has room for 1, 2, 2, 3 and 4 cells along one side."""
    box = [20.0, 20.0, 20.0]
    box[axis] = length
    d = np.zeros(3)
    d[axis] = 0.75
    s, nl = make(msg, [0.1 - d, 0.1 + d], box=tuple(box), rcut=2.0)
    p = samos.Potential(s)
    p.add_pair("soft", nl, k=10.0, use_particle_radii=True)
    p.compute()
    assert p.pair_energy("soft") == pytest.approx(0.5 * 10 * 0.5**2)


def saddle_z(r, R):
    return (r[:, 0]**2 - r[:, 1]**2) / (2 * R)


@pytest.mark.parametrize("dynamics", ["brownian", "nve"])
def test_saddle(msg, dynamics):
    R, rim, N = 6.0, 8.0, 150
    rng = np.random.default_rng(4)
    rho, phi = rim * np.sqrt(rng.random(N)), 2 * np.pi * rng.random(N)
    r = np.column_stack([rho * np.cos(phi), rho * np.sin(phi), np.zeros(N)])
    r[:, 2] = saddle_z(r, R)
    s, nl = make(msg, r, n=rng.normal(size=(N, 3)), v=rng.normal(size=(N, 3)), box=(20.0, 20.0, 20.0), rcut=2.0, periodic=False)
    con = samos.Constrainer(s)
    con.add("saddle", R=R, rim=rim, tol=1e-10)
    pot, al = samos.Potential(s), samos.Aligner(s)
    im = samos.IntegratorManager(s, con, pot, al, nl)
    im.set_dt(0.002)
    if dynamics == "brownian":
        pot.add_external("self_propulsion", alpha=3.0)
        im.add("brownian_pos", seed=1, mu=1.0)
        im.add("brownian_align", seed=2, nu=0.1)
    else:
        im.add("nve")
    sim = samos.Simulation(s, im, con, pot, al, nl)
    sim.run(1, verbose=False)
    v0 = np.linalg.norm(s.velocities, axis=1)
    touched = 0
    for _ in range(20):
        sim.run(200, verbose=False)
        x, n = np.array(s.positions), np.array(s.directors)
        normal = np.column_stack([-x[:, 0] / R, x[:, 1] / R, np.ones(N)])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        np.testing.assert_allclose(x[:, 2], saddle_z(x, R), atol=1e-8)
        assert np.hypot(x[:, 0], x[:, 1]).max() <= rim * (1 + 1e-9)
        np.testing.assert_allclose(np.sum(n * normal, axis=1), 0, atol=1e-9)
        np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1, atol=1e-12)
        touched += np.sum(np.hypot(x[:, 0], x[:, 1]) > 0.999 * rim)
    assert touched > 0
    if dynamics == "nve":      # free particles slide along geodesics at constant speed, also when the rim reflects them
        np.testing.assert_allclose(np.linalg.norm(s.velocities, axis=1), v0, rtol=0.02)


def test_saddle_rim_ignores_rounding(msg):
    """Particles that were put back on the rim must not be reflected or not because of the last digit of their position."""
    R, rim, N = 10.0, 8.0, 40

    def path(error):
        phi = 2 * np.pi * np.arange(N) / N + 0.1
        r = rim * (1 + error) * np.column_stack([np.cos(phi), np.sin(phi), np.zeros(N)])
        r[:, 2] = saddle_z(r, R)
        v = 0.4 * np.column_stack([np.cos(phi + 0.7), np.sin(phi + 0.7), np.zeros(N)])
        s, nl = make(msg, r, n=v, v=v, box=(40.0, 40.0, 40.0), rcut=0.5, periodic=False)
        con = samos.Constrainer(s)
        con.add("saddle", R=R, rim=rim)
        al = samos.Aligner(s)
        al.add_pair("vicsek", nl, rcut=0.5)
        im = samos.IntegratorManager(s, con, None, al, nl)
        im.set_dt(1.0)
        im.add("vicsek", seed=1, v0=0.4, eta=0.2, mu=0.0)
        samos.Simulation(s, im, con, None, al, nl).run(20, verbose=False)
        return np.array(s.positions)

    exact = path(0.0)
    for error in (-1e-15, -3e-16, 3e-16, 1e-15):
        np.testing.assert_allclose(path(error), exact, atol=1e-9)


@pytest.mark.parametrize("args", [dict(R=-1.0), dict(R=5.0, rim=11.0), dict(R=1.0, rim=9.0)])
def test_saddle_has_to_fit(msg, args):
    s, _ = make(msg, [[0, 0, 0]], box=(20.0, 20.0, 20.0))
    with pytest.raises(RuntimeError, match="[Ss]addle"):
        samos.Constrainer(s).add("saddle", **args)


def test_self_propulsion_has_no_energy(msg):
    s, nl = make(msg, [[0, 0, 0], [3, 0, 0]])
    p = samos.Potential(s)
    p.add_external("self_propulsion", alpha=1.0)
    p.compute()
    assert p.external_energy("self_propulsion") == 0.0


def test_cylinder_keeps_normals_and_images(tmp_path, msg):
    """A particle that moves along the axis crosses the box and is still followed."""
    lz, v, dt = 10.0, 5.0, 0.01
    c = samos.Configuration(box=(20, 20, lz), periodic=True)
    c.add_particles([[4.0, 0, 0], [0, -4.0, 0]], n=[[0, 0, 1], [0.6, 0, 0.8]])
    path = tmp_path / "cylinder.json"
    c.write(path)
    s = samos.System(str(path), messenger=msg)
    nl = samos.NeighbourList(s, rcut=2.0, pad=0.5)
    cons = samos.Constrainer(s)
    cons.add("cylinder", r=4.0)
    p = samos.Potential(s)
    p.add_external("self_propulsion", alpha=v)
    im = samos.IntegratorManager(s, cons, p, None, nl)
    im.set_dt(dt)
    im.add("brownian_pos", mu=1.0, temperature=0, seed=1)
    samos.Simulation(s, im, cons, p, None, nl).run(499)
    out = tmp_path / "end.json"
    s.write_configuration(str(out))
    q = json.loads(out.read_text())["particles"]
    assert q[0]["r"][2] + lz * q[0]["image"][2] == pytest.approx(500 * v * dt)
    for x in q:
        np.testing.assert_allclose(x["normal"], [x["r"][0] / 4, x["r"][1] / 4, 0], atol=1e-9)
        assert abs(np.dot(x["n"], x["normal"])) < 1e-9


@pytest.mark.parametrize("surface", ["charges", "crowded", "none"])
def test_fire_finds_a_minimum(tmp_path, msg, surface):
    """On a sphere, twelve charges form an icosahedron (Thomson problem) and crowded discs come to rest."""
    n = {"charges": 12, "crowded": 200, "none": 12}[surface]
    R, rng = 10.0, np.random.default_rng(3)
    r = rng.normal(size=(n, 3))
    r *= R / np.linalg.norm(r, axis=1)[:, None]
    c = samos.Configuration(box=(50, 50, 50), periodic=False)
    c.add_particles(r, n=np.cross(r, [0.3, 0.5, 0.8]), radius=1.4 * rng.uniform(0.8, 1.2, n))
    path = tmp_path / "fire.json"
    c.write(path)
    s = samos.System(str(path), messenger=msg)
    nl = samos.NeighbourList(s, rcut=3.5, pad=0.5)
    cons, p = samos.Constrainer(s), samos.Potential(s)
    if surface == "none":
        cons.add("none")
        p.add_external("harmonic", k=1.0)
    else:
        cons.add("sphere", r=R)
        if surface == "charges":
            p.add_pair("coulomb", nl, alpha=100.0)
        else:
            p.add_pair("soft", nl, k=10.0, use_particle_radii=True)
    im = samos.IntegratorManager(s, cons, p, None, nl)
    im.set_dt(0.02)
    im.add("fire", dt_max=0.2, f_tolerance=1e-12, e_tolerance=1e-15)
    samos.Simulation(s, im, cons, p, None, nl).run(6000)
    s.reset_forces()
    p.compute()
    x, f = s.positions, s.forces
    along = f if surface == "none" else f - np.sum(f * x, axis=1)[:, None] * x / R**2
    assert np.abs(along).max() < 1e-7
    if surface == "charges":
        assert p.pair_energy("coulomb") * R / 100 == pytest.approx(49.165253, abs=1e-5)
