"""Tests of the SAMoS Python interface.

Run with:  PYTHONPATH=python python -m pytest tests
"""

import gc
import gzip
import json

import numpy as np
import pytest

import samos
from samos import legacy


def write_sphere(path, n=200, radius=10.0, seed=3):
    """Write particles on a sphere in the keyed SAMoS input format."""
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    r = radius * v
    t = np.cross(v, rng.normal(size=(n, 3)))
    t /= np.linalg.norm(t, axis=1)[:, None]
    with open(path, "w") as f:
        f.write("# id type radius x y z vx vy vz nx ny nz\n")
        for i in range(n):
            f.write(f"{i} 1 1.0 {r[i,0]} {r[i,1]} {r[i,2]} 0 0 0 {t[i,0]} {t[i,1]} {t[i,2]}\n")


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    write_sphere(tmp_path / "sphere.dat")
    yield tmp_path
    gc.collect()


def build(config=True):
    msg = samos.Messenger("messages.msg")
    if config:
        msg.add_config_file("sphere", "json")
    box = samos.Box(30, 30, 30)
    sys = samos.System("sphere.dat", box, msg)
    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)
    constraints = samos.Constrainer(sys)
    constraints.add("sphere", r=10)
    pot = samos.Potential(sys)
    pot.add_pair("soft", nlist, k=10.0, a=1.0)
    aligner = samos.Aligner(sys)
    aligner.add_pair("polar", nlist, J=1.0)
    integrators = samos.IntegratorManager(sys, constraints, pot, aligner, nlist)
    integrators.set_dt(0.01)
    return dict(msg=msg, sys=sys, nlist=nlist, constraints=constraints, pot=pot, aligner=aligner, integrators=integrators)


def test_available():
    av = samos.available()
    assert "sphere" in av["constraint"]
    assert "soft" in av["pair_potential"]
    assert "brownian" in av["integrator"]


def test_classes_and_run(workdir):
    o = build()
    sys, pot, aligner, nlist = o["sys"], o["pot"], o["aligner"], o["nlist"]
    assert len(sys) == 200 and sys.box.lx == 30.0
    pot.add_external("self_propulsion", alpha=1.0)
    im = o["integrators"]
    assert im.add("brownian_pos", seed=0, mu=1.0) == "brownian_pos_all"
    im.add("brownian_align", seed=0, nu=0.01)
    assert sorted(im.names) == ["brownian_align_all", "brownian_pos_all"]

    sim = samos.Simulation(sys, im, o["constraints"], pot, aligner, nlist)
    sim.add_log(samos.Logger(sys, "sphere.log", pot, aligner, freq=10, velocity=True, soft_energy=True, polar_align=True))
    sim.add_dump(samos.Dump(sys, "traj", type="xyz", freq=50, multi=True, compress=True))
    sim.add_dump(samos.Dump(sys, "snap", nlist, type="full", freq=100, multi=True, id=True, coordinate=True,
                            velocity=True, director=True, keys=True))
    r0 = sys.positions
    sim.run(100, verbose=False)
    assert sim.time_step == 101
    r = sys.positions
    assert r.shape == (200, 3) and not np.allclose(r, r0)
    np.testing.assert_allclose(np.linalg.norm(r, axis=1), 10.0, rtol=1e-6)
    p = sys[0]
    assert p.x == r[0, 0] and p.id == 0 and "all" in p.groups
    sim.run(50, verbose=False)
    assert sim.time_step == 152

    del sim, o, sys, pot, aligner, nlist, im, p   # p (a Particle view) keeps the System alive
    gc.collect()   # destroying the objects flushes and closes all outputs
    with gzip.open(workdir / "traj_0000000050.xyz.gz", "rt") as f:
        assert f.readline().strip() == "200"
    log = (workdir / "sphere.log").read_text().splitlines()
    assert len([l for l in log if not l.startswith("#")]) == 16
    assert (workdir / "snap_0000000100.dat").exists()
    config = json.loads((workdir / "sphere.json").read_text())
    assert config["constraint"]["sphere"]["r"] == "10"


def test_parameter_conversion(workdir):
    o = build(config=False)
    # dict for Python keywords, numpy scalars, integral floats for integer parameters
    o["sys"].add_group("g1", {"type": np.int64(1)})
    assert o["sys"].has_group("g1")
    o["integrators"].add("brownian", {"seed": 1.0}, mu=np.float32(1.0), v0=0.5, nu=0.0, group="g1")
    with pytest.raises(Exception):
        o["integrators"].add("brownian", seed=1, group="g1")   # already exists
    o["integrators"].remove("brownian", "g1")
    assert o["integrators"].names == []


def test_particle_data(workdir):
    sys = build(config=False)["sys"]
    v = np.zeros((len(sys), 3))
    v[:, 0] = 1.0
    sys.velocities = v
    np.testing.assert_array_equal(sys.velocities, v)
    with pytest.raises(ValueError):
        sys.velocities = np.zeros((3, 3))
    assert list(sys.ids[:3]) == [0, 1, 2]
    assert set(sys.types) == {1}
    sys[1].vx = 7.0
    assert sys.velocities[1, 0] == 7.0


def test_errors(workdir):
    o = build(config=False)
    with pytest.raises(ValueError, match="Unknown pair potential"):
        o["pot"].add_pair("does_not_exist", o["nlist"])
    with pytest.raises(RuntimeError, match="No pair potential named"):
        o["pot"].set_pair_params("lj", type_1=1, type_2=1, eps=1.0)
    sim = samos.Simulation(o["sys"], o["integrators"], o["constraints"])
    with pytest.raises(RuntimeError, match="Integrator not defined"):
        sim.run(1)
    im = samos.IntegratorManager(o["sys"], o["constraints"])
    o2 = samos.System("sphere.dat", samos.Box(30, 30, 30), o["msg"])
    with pytest.raises(RuntimeError, match="timestep"):
        samos.IntegratorManager(o2, samos.Constrainer(o2)).add("brownian")
    del im


LEGACY = """\
# a comment
messages messages.msg
config sphere { type = json }
box fixed { lx = 30.0;  ly = 30.0;  lz = 30.0 }
input sphere.dat
nlist { rcut = 2.4; pad = 0.5 }
dump snap { type=full; start=0; freq=10; multi; id; type; coordinate; keys }
constraint sphere { r = 10 }
pair_potential vp { K = 1.0; lambda = -5.7 }
# pair_potential soft { k = 10.0 }
integrator nve { dt=0.001; limit=0.0001 }
run 20
disable nve { group = all }
"""


def test_legacy_parse_and_convert():
    cmds = legacy.parse(LEGACY.splitlines())
    assert [c.name for c in cmds][:3] == ["messages", "config", "box"]
    dump = cmds[5]
    # the first occurrence of a key wins, as in the old Spirit parser
    assert dump.params["type"] == "full" and dump.params["multi"] == ""
    script = legacy.convert(LEGACY.splitlines(), "x.conf")
    for line in [
        "msg = samos.Messenger('messages.msg')",
        "msg.add_config_file('sphere', 'json')",
        "box = samos.Box(30.0, 30.0, 30.0)",
        "sys = samos.System('sphere.dat', box, msg)",
        "nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)",
        "dumps.append(samos.Dump(sys, 'snap', nlist, type='full', start=0, freq=10, multi=True, id=True, coordinate=True, keys=True))",
        "constraints = samos.Constrainer(sys)",
        "pot.add_pair('vp', nlist, params={'K': 1.0, 'lambda': -5.7})",
        "# pot.add_pair('soft', nlist, k=10.0)",
        # the old per-integrator dt becomes the global time step
        "integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)\nintegrators.set_dt(0.001)\nintegrators.add('nve', limit=0.0001)",
        "sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)\nfor d in dumps:\n    sim.add_dump(d)\nsim.run(20)",
        "integrators.remove('nve')",
    ]:
        assert line in script, line
    compile(script, "x.py", "exec")


def test_legacy_run(workdir):
    conf = LEGACY.replace("pair_potential vp { K = 1.0; lambda = -5.7 }", "pair_potential soft { k = 10.0 }")
    (workdir / "test.conf").write_text(conf)
    legacy.run_file(workdir / "test.conf", verbose=False)
    assert (workdir / "snap_0000000020.dat").exists()
    assert json.loads((workdir / "sphere.json").read_text())["run"]["nve_all"]["steps"] == "20"
