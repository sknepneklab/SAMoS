"""Tests of JSON configurations (initial conditions in a single file).

Run with:  PYTHONPATH=python python -m pytest tests
"""

import gc
import json
from pathlib import Path

import numpy as np
import pytest

import samos
from samos.__main__ import main as cli
from samos.configuration import Configuration, convert_legacy

REPO = Path(__file__).resolve().parents[1]
CONFIGS = REPO / "configurations"


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield tmp_path
    gc.collect()


def minimal(**particle):
    p = {"id": 0, "r": [0.0, 0.0, 0.0]}
    p.update(particle)
    return {"format": "samos", "schema_version": 1, "box": {"lengths": [10.0, 10.0, 10.0]},
            "particles": [p, {"id": 1, "r": [1.0, 0.0, 0.0]}]}


def load(path, msg=None):
    return samos.System(str(path), messenger=msg or samos.Messenger("messages.msg"))


def polymers(n_chains=6, length=8, L=30.0, seed=2):
    """Straight chains on a plane with random directors, as arrays."""
    rng = np.random.default_rng(seed)
    r, n, bonds, angles = [], [], [], []
    for c in range(n_chains):
        y = -L / 2 + (c + 0.5) * L / n_chains
        for k in range(length):
            i = len(r)
            r.append([-length / 2 + k + 0.05 * rng.normal(), y + 0.05 * rng.normal(), 0.0])
            t = rng.uniform(0, 2 * np.pi)
            n.append([np.cos(t), np.sin(t), 0.0])
            if k > 0:
                bonds.append([i - 1, i])
            if k > 1:
                angles.append([i - 2, i - 1, i])
    return np.array(r), np.array(n), np.array(bonds), np.array(angles)


# ------------------------------------------------------------------------- reading


def test_defaults(workdir):
    Path("min.json").write_text(json.dumps(minimal()))
    sys = load("min.json")
    assert len(sys) == 2 and not sys.periodic
    b = sys.box
    assert (b.lx, b.ly, b.lz) == (10.0, 10.0, 10.0)
    p = sys[0]
    assert (p.type, p.radius, p.length, p.parent, p.mass) == (1, 1.0, 1.0, -1, 1.0)
    assert (p.nx, p.ny, p.nz) == (1.0, 0.0, 0.0)
    assert (p.vx, p.vy, p.vz) == (0.0, 0.0, 0.0)
    assert np.isclose(p.A0, np.pi, rtol=1e-10)
    assert not p.boundary and not p.in_tissue
    assert sys.ntypes == 1 and sys.num_bonds == 0
    assert not sys.has_group("tissue")


def test_all_particle_fields(workdir):
    rec = {"type": 2, "radius": 0.5, "v": [0.1, 0.2, 0.3], "n": [0.0, 1.0, 0.0], "normal": [0.0, 0.0, 1.0],
           "omega": 0.7, "length": 2.5, "image": [1, -2, 0], "parent": 1, "mass": 3.0, "A0": 2.0,
           "default_A0": 1.5, "age": 4.0, "boundary": True, "in_tissue": True}
    d = minimal(**rec)
    d["num_types"] = {"particles": 3}
    Path("all.json").write_text(json.dumps(d))
    sys = load("all.json")
    p = sys[0]
    assert (p.type, p.radius, p.length, p.parent, p.mass, p.omega, p.age) == (2, 0.5, 2.5, 1, 3.0, 0.7, 4.0)
    assert (p.vx, p.vy, p.vz, p.nx, p.ny, p.nz, p.Nx, p.Ny, p.Nz) == (0.1, 0.2, 0.3, 0, 1, 0, 0, 0, 1)
    assert (p.A0, p.boundary, p.in_tissue) == (2.0, True, True)
    assert sys.ntypes == 3
    # tissue groups exist; particle 1 has no tissue flags, so it is part of the environment
    assert sys.has_group("tissue") and "boundary" in p.groups and "environment" in sys[1].groups
    # the writer reproduces every field
    out = json.loads(sys.to_json())
    q = out["particles"][0]
    for key, value in rec.items():
        assert q[key] == value, key
    assert out["particles"][1]["in_tissue"] is False


def test_records_in_any_order_and_metadata(workdir):
    d = minimal()
    d["particles"].reverse()
    d["metadata"] = {"author": "test", "nested": {"a": [1, 2]}}
    Path("rev.json").write_text(json.dumps(d))
    sys = load("rev.json")
    assert sys[0].x == 0.0 and sys[1].x == 1.0


@pytest.mark.parametrize("change,message", [
    (lambda d: d.update(format="hoomd"), "format"),
    (lambda d: d.update(schema_version=2), "newer than the supported"),
    (lambda d: d.update(unknown=1), "unknown key"),
    (lambda d: d["particles"][0].update(positon=[0, 0, 0]), "particles[0].positon: unknown key"),
    (lambda d: d["particles"][0].pop("id"), "particles[0].id: required field is missing"),
    (lambda d: d["particles"][1].update(id=5), "ids have to be 0, 1, ..., 1"),
    (lambda d: d["particles"][1].update(id=0), "duplicate id"),
    (lambda d: d["particles"][0].update(r=[0, 0, 20.0]), "particles[0].r: particle is outside the box"),
    (lambda d: d["particles"][0].update(r=[0, 0]), "particles[0].r: expected an array of three numbers"),
    (lambda d: d["particles"][0].update(type=1.0), "particles[0].type: expected an integer"),
    (lambda d: d["particles"][0].update(type=0), "positive integers"),
    (lambda d: d["particles"][0].update(radius=-1.0), "particles[0].radius: has to be positive"),
    (lambda d: d["particles"][0].update(boundary=1), "particles[0].boundary: expected true or false"),
    (lambda d: d["particles"][0].update(molecule=0), "either all or no particles"),
    (lambda d: [p.update(molecule=2 * p["id"]) for p in d["particles"]], "molecule ids have to be 0, 1, ..., M-1"),
    (lambda d: d.update(box={"lengths": [10, 10, 0]}), "box.lengths[2]: box lengths have to be positive"),
    (lambda d: d.update(box={"lengths": [10, 10, 10], "pbc": True}), "box.pbc: unknown key"),
    (lambda d: d.update(bonds=[{"id": 0, "particles": [0, 0]}]), "a particle appears more than once"),
    (lambda d: d.update(bonds=[{"id": 0, "particles": [0, 2]}]), "bonds[0].particles[1]: there is no particle with id 2"),
    (lambda d: d.update(angles=[{"id": 0, "particles": [0, 1]}]), "expected an array of 3 particle ids"),
    (lambda d: d.update(boundary_neighbours=[[0, 1]]), "is not a boundary particle"),
    (lambda d: (d.update(bonds=[{"id": 0, "type": 3, "particles": [0, 1]}]), d.update(num_types={"bonds": 2})),
     "num_types.bonds: is smaller than the largest type present"),
    (lambda d: d.update(metadata=[1, 2]), "metadata: expected an object"),
])
def test_invalid_documents(workdir, change, message):
    d = minimal()
    change(d)
    Path("bad.json").write_text(json.dumps(d))
    with pytest.raises(RuntimeError) as err:
        load("bad.json")
    assert message in str(err.value)
    assert "bad.json" in str(err.value)


@pytest.mark.parametrize("text,message", [
    ('{"format": "samos", "format": "samos"}', 'duplicate key "format"'),
    ('{"format": "samos", "schema_version": 1, "box": {"lengths": [1, 1, 1]}, '
     '"particles": [{"id": 0, "r": [0, 0, 0], "type": 1, "type": 2}]}', 'duplicate key "type"'),
    ('{"format": "samos", "schema_version": 1, "box": {"lengths": [1, 1, NaN]}}', "parse error"),
    ('{"format": "samos",', "parse error"),
])
def test_malformed_json(text, message):
    with pytest.raises(RuntimeError) as err:
        samos.check_configuration(text, "doc.json")
    assert message in str(err.value)


def test_sibling_objects_may_share_keys():
    """Keys are unique per object, not per document."""
    d = minimal(type=1)
    d["particles"][1]["type"] = 1
    samos.check_configuration(json.dumps(d))


def test_python_api_checks(workdir):
    Path("min.json").write_text(json.dumps(minimal()))
    with pytest.raises(ValueError):
        samos.System("min.json", samos.Box(10, 10, 10))
    with pytest.raises(ValueError):
        samos.System("min.json", periodic=True)
    with pytest.raises(ValueError):
        samos.System("legacy.dat")      # legacy files need a box


# --------------------------------------------------------- legacy input, round trips


@pytest.mark.parametrize("example,args", [
    ("cells_fixed", dict(particles="fixed.input", box=(100, 100, 10), boundary="fixed.boundary")),
    ("filaments_on_plane", dict(particles="filaments.input", box=(61, 61, 2), periodic=True,
                                bonds="filaments.bonds", angles="filaments.angles")),
    ("soft_on_sphere", dict(particles="sphere.dat", box=(30, 30, 30))),
])
def test_legacy_conversion_is_exact(workdir, example, args):
    d = CONFIGS / example
    files = {k: (d / v if k in ("particles", "bonds", "angles", "boundary") else v) for k, v in args.items()}
    conf = convert_legacy(output="conv.json", **files)
    assert len(conf) > 0
    # the system read from the legacy files and from JSON are the same
    msg = samos.Messenger("messages.msg")
    legacy = samos.System(str(files["particles"]), samos.Box(*files["box"]), msg, periodic=files.get("periodic", False))
    if "bonds" in files:
        legacy.read_bonds(str(files["bonds"]))
    if "angles" in files:
        legacy.read_angles(str(files["angles"]))
    if "boundary" in files:
        legacy.read_cell_boundary(str(files["boundary"]))
    new = load("conv.json", msg)
    a, b = json.loads(legacy.to_json()), json.loads(new.to_json())
    a.pop("metadata"), b.pop("metadata")
    assert a == b
    assert [sorted(new[i].groups) for i in range(len(new))] == [sorted(legacy[i].groups) for i in range(len(legacy))]
    # dropping default values does not change the system
    small = Configuration.read("conv.json").drop_defaults()
    small.write("small.json")
    c = json.loads(load("small.json", msg).to_json())
    c.pop("metadata")
    assert c == a
    assert Path("small.json").stat().st_size < Path("conv.json").stat().st_size


def run_polymers(sys, steps=200):
    nlist = samos.NeighbourList(sys, rcut=3.0, pad=0.5)
    cons = samos.Constrainer(sys)
    cons.add("plane")
    pot = samos.Potential(sys)
    pot.add_pair("soft", nlist, k=10.0)
    pot.add_bond("harmonic", k=100.0, l_eq=1.0)
    pot.add_angle("harmonic", k=5.0)
    pot.add_external("self_propulsion", alpha=0.5)
    im = samos.IntegratorManager(sys, cons, pot, None, nlist)
    im.set_dt(0.002)
    im.add("brownian_pos", seed=3, mu=1.0)
    sim = samos.Simulation(sys, im, cons, pot, None, nlist)
    sim.run(steps, verbose=False)
    return sys.positions.copy()


def test_simulations_from_legacy_and_json_are_identical(workdir):
    r, n, bonds, angles = polymers()
    # legacy files
    with open("p.dat", "w") as f:
        f.write("keys: id type x y z nx ny nz\n")
        for i in range(len(r)):
            f.write(f"{i} 1 {r[i,0]!r} {r[i,1]!r} 0.0 {n[i,0]!r} {n[i,1]!r} 0.0\n")
    with open("p.bonds", "w") as f:
        for k, (i, j) in enumerate(bonds):
            f.write(f"{k} 1 {i} {j}\n")
    with open("p.angles", "w") as f:
        for k, (i, j, l) in enumerate(angles):
            f.write(f"{k} 1 {i} {j} {l}\n")
    # the same system as a JSON configuration built in Python
    conf = Configuration(box=(30.0, 30.0, 4.0), periodic=True)
    conf.add_particles(r[:, :2], n=n[:, :2])
    conf.add_bonds(bonds)
    conf.add_angles(angles)
    conf.write("p.json")

    msg = samos.Messenger("messages.msg")
    legacy = samos.System("p.dat", samos.Box(30.0, 30.0, 4.0), msg, periodic=True)
    legacy.read_bonds("p.bonds")
    legacy.read_angles("p.angles")
    new = load("p.json", msg)
    assert new.num_bonds == len(bonds) and new.num_angles == len(angles)
    assert np.array_equal(run_polymers(legacy), run_polymers(new))


# --------------------------------------------------------------- writing / restarts


def test_json_dump_restart(workdir):
    r, n, bonds, angles = polymers()
    conf = Configuration(box=(30.0, 30.0, 4.0), periodic=True, metadata={"description": "polymers"})
    conf.add_particles(r, n=n, type=np.where(np.arange(len(r)) % 2 == 0, 1, 2))
    conf.add_bonds(bonds)
    conf.add_angles(angles, exclude=False)
    conf.num_types = {"particles": 3, "bonds": 2}
    conf.write("start.json")

    msg = samos.Messenger("messages.msg")
    sys = load("start.json", msg)
    assert sys.ntypes == 3
    nlist = samos.NeighbourList(sys, rcut=3.0, pad=0.5)
    cons = samos.Constrainer(sys)
    cons.add("plane")
    pot = samos.Potential(sys)
    pot.add_pair("soft", nlist, k=10.0)
    pot.add_bond("harmonic", k=100.0, l_eq=1.0)
    im = samos.IntegratorManager(sys, cons, pot, None, nlist)
    im.set_dt(0.005)
    im.add("brownian_pos", seed=3, mu=1.0)
    sim = samos.Simulation(sys, im, cons, pot, None, nlist)
    sim.add_dump(samos.Dump(sys, "snap", nlist, type="json", freq=50))
    sim.run(100, verbose=False)
    del sim
    gc.collect()

    snap = Configuration.read("snap_0000000100.json")
    assert snap.metadata["step"] == 100 and np.isclose(snap.metadata["time"], 0.5)
    assert snap.periodic and snap.box == [30.0, 30.0, 4.0]
    assert snap.num_types == {"particles": 3, "bonds": 2, "angles": 1}
    assert all(a.get("exclude") is False for a in snap.angles)
    assert all(b.get("exclude") is True for b in snap.bonds)
    # the snapshot is the state of the system when it was written (before the integration step)
    restart = load("snap_0000000100.json", msg)
    s = json.loads(restart.to_json())
    assert np.allclose(restart.positions, snap.positions())
    assert [p["image"] for p in s["particles"]] == [p["image"] for p in snap.particles]
    assert len(list(Path(".").glob("snap_*.json"))) == 3
    assert not list(Path(".").glob("*.tmp"))


def test_json_dump_options(workdir):
    Path("min.json").write_text(json.dumps(minimal()))
    sys = load("min.json")
    with pytest.raises(RuntimeError):
        samos.Dump(sys, "x", type="json", compress=True)
    with pytest.raises(RuntimeError):
        samos.Dump(sys, "x", type="json", group="all_but_not")


def test_configuration_builder(workdir):
    conf = Configuration(box=(20, 20, 20))
    ids = conf.add_particles([[0, 0], [1, 0], [2, 0]], type=[1, 2, 1], A0=2.0, boundary=[True, True, False])
    assert list(ids) == [0, 1, 2]
    assert conf.add_particle([3, 0, 1], molecule=None) == 3
    conf.add_boundary_neighbours([[0, 1]])
    p = conf.particles
    assert p[0] == {"id": 0, "r": [0.0, 0.0, 0.0], "type": 1, "A0": 2.0, "boundary": True}
    assert p[3] == {"id": 3, "r": [3.0, 0.0, 1.0]}
    with pytest.raises(TypeError):
        conf.add_particles([[0, 0, 0]], colour=1)
    with pytest.raises(ValueError):
        conf.add_particles([[0, 0, 0], [1, 1, 1]], type=[1, 2, 3])
    with pytest.raises(ValueError):
        conf.add_particles([[0, 0, np.nan]])
    with pytest.raises(ValueError):
        conf.add_particles([[0, 0, 0]], boundary=1)
    # particle 3 has no boundary flag -> environment; the reader agrees
    conf.write("b.json")
    sys = load("b.json")
    assert [sys[i].in_tissue for i in range(4)] == [True, True, True, False]
    # an invalid configuration is not written
    conf.add_bonds([[0, 7]])
    with pytest.raises(RuntimeError, match="there is no particle with id 7"):
        conf.write("bad.json")
    assert not Path("bad.json").exists()


def test_cli_convert_input(workdir, capsys):
    d = CONFIGS / "cells_fixed"
    assert cli(["convert-input", str(d / "fixed.input"), "--box", "100", "100", "10",
                "--boundary", str(d / "fixed.boundary"), "-o", "cells.json"]) == 0
    conf = Configuration.read("cells.json")
    assert len(conf) == 1496 and len(conf.boundary_neighbours) == 496
    assert conf.metadata["converted_from"]["boundary"].endswith("fixed.boundary")
    assert "Wrote cells.json" in capsys.readouterr().out
