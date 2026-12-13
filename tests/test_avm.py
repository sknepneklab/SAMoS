"""Tests of the Active Vertex Model (vertex_particle pair potential), tissue meshes and VTP output.

The model is described in Barton, Henkes, Weijer and Sknepnek, PLoS Comput. Biol. 13, e1005569 (2017).
The energy of a tissue is

    E = sum_i [ K_i/2 (A_i - A0_i)^2 + Gamma_i/2 P_i^2 + sum_{junctions mu of i} lambda_mu l_mu ],

where cells are the dual (Voronoi) polygons of the Delaunay triangulation of cell centres.

Run with:  PYTHONPATH=python python -m pytest tests
"""

import gc
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

import samos

pytestmark = pytest.mark.skipif(not samos.has_cgal, reason="tissue simulations require CGAL")

REPO = Path(__file__).resolve().parents[1]
CELLS_FIXED = REPO / "configurations" / "cells_fixed"


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    yield tmp_path
    gc.collect()


# --------------------------------------------------------------------------- helpers


def write_cells(path, x, y, types=None, A0=np.pi, seed=0):
    """Write cell centres in a plane (keyed SAMoS input format)."""
    n = len(x)
    types = np.ones(n, dtype=int) if types is None else np.asarray(types)
    th = np.random.default_rng(seed).uniform(0.0, 2.0 * np.pi, n)
    with open(path, "w") as f:
        f.write("keys: id type x y z nx ny nz nvx nvy nvz area boundary\n")
        for i in range(n):
            f.write(f"{i} {types[i]} {x[i]!r} {y[i]!r} 0.0 {np.cos(th[i])!r} {np.sin(th[i])!r} 0.0 0.0 0.0 1.0 {A0!r} 0\n")


def random_centres(n, Lx, Ly, seed):
    rng = np.random.default_rng(seed)
    return rng.uniform(-Lx / 2, Lx / 2, n), rng.uniform(-Ly / 2, Ly / 2, n)


def hexagonal_lattice(nx, ny, a):
    """Triangular lattice of cell centres (regular hexagonal cells) that fits a periodic box."""
    assert ny % 2 == 0
    Lx, Ly = nx * a, ny * a * np.sqrt(3.0) / 2.0
    j, i = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    x = (i + 0.5 * (j % 2)) * a - Lx / 2 + 0.25 * a
    y = j * a * np.sqrt(3.0) / 2.0 - Ly / 2 + 0.25 * a
    return x.ravel(), y.ravel(), Lx, Ly


class Tissue:
    """A planar tissue with the vertex_particle potential. Keeps all objects alive."""

    def __init__(self, datafile, box, periodic, boundary=None, method="auto", pair_lambda=None, centroid=False, **vp):
        self.msg = samos.Messenger("messages.msg")
        self.sys = samos.System(str(datafile), samos.Box(*box), self.msg, periodic=periodic)
        nl = dict(rcut=2.4, pad=0.5, triangulation=True)
        if boundary is not None:
            self.sys.read_cell_boundary(str(boundary))
            nl.update(build_faces=True, static_boundary=True)
        if periodic:
            nl["periodic_triangulation"] = method
        if centroid:
            nl["centroid"] = True
        self.nlist = samos.NeighbourList(self.sys, **nl)
        self.pot = samos.Potential(self.sys)
        params = dict(K=1.0, gamma=1.0)
        params["lambda"] = vp.pop("lam", -5.7)
        params.update(vp)
        self.pot.add_pair("vp", self.nlist, params=params)
        for (ti, tj), lam in (pair_lambda or {}).items():
            self.pot.set_pair_params("vp", type_1=ti, type_2=tj, params={"lambda": lam})

    def energy_forces(self):
        self.sys.update_mesh()
        self.sys.reset_forces()
        self.pot.compute()
        return self.pot.pair_energy("vp"), self.sys.forces.copy()

    def fd_error(self, ids, h=1e-6):
        """Worst relative difference between forces and -dE/dr computed with central differences."""
        r0 = self.sys.positions.copy()
        _, F = self.energy_forces()
        worst = 0.0
        for i in ids:
            g = np.zeros(2)
            for a in range(2):
                r = r0.copy()
                r[i, a] += h
                self.sys.positions = r
                Ep, _ = self.energy_forces()
                r = r0.copy()
                r[i, a] -= h
                self.sys.positions = r
                Em, _ = self.energy_forces()
                g[a] = -(Ep - Em) / (2 * h)
            self.sys.positions = r0
            worst = max(worst, np.abs(g - F[i, :2]).max() / max(np.abs(g).max(), 1e-8))
        self.energy_forces()
        return worst


def open_tissue(workdir, heterotypic=False, **vp):
    """Tissue with an open, fixed boundary (configurations/cells_fixed)."""
    datafile = CELLS_FIXED / "fixed.input"
    pair_lambda = None
    if heterotypic:
        # internal cells alternate between types 2 and 3; boundary particles are type 1
        lines = datafile.read_text().splitlines()
        out = [lines[0]]
        for line in lines[1:]:
            c = line.split()
            if c and c[1] == "2" and int(c[0]) % 2 == 1:
                c[1] = "3"
            out.append(" ".join(c))
        datafile = workdir / "hetero.input"
        datafile.write_text("\n".join(out) + "\n")
        pair_lambda = {(2, 2): -5.7, (3, 3): -5.2, (2, 3): -3.0}
    return Tissue(datafile, (100, 100, 10), False, boundary=CELLS_FIXED / "fixed.boundary",
                  pair_lambda=pair_lambda, **vp)


def periodic_tissue(workdir, n=150, Lx=22.0, Ly=22.0, seed=3, heterotypic=False, method="auto", **vp):
    x, y = random_centres(n, Lx, Ly, seed)
    types = 1 + np.arange(n) % 2 if heterotypic else None
    write_cells(workdir / "cells.dat", x, y, types)
    pair_lambda = {(1, 1): -4.0, (2, 2): -3.5, (1, 2): -1.0} if heterotypic else None
    return Tissue(workdir / "cells.dat", (Lx, Ly, 10.0), True, method=method, pair_lambda=pair_lambda, **vp)


def interior(t):
    return [i for i in range(len(t.sys)) if not t.sys[i].boundary]


def boundary(t):
    return [i for i in range(len(t.sys)) if t.sys[i].boundary]


# ---------------------------------------------------------------- forces (finite differences)


def test_forces_open_boundary(workdir):
    t = open_tissue(workdir)
    rng = np.random.default_rng(1)
    ids = list(rng.choice(interior(t), 6, replace=False)) + list(rng.choice(boundary(t), 4, replace=False))
    assert t.fd_error(ids) < 1e-4


def test_forces_open_boundary_heterotypic(workdir):
    t = open_tissue(workdir, heterotypic=True)
    ids = np.random.default_rng(2).choice(interior(t), 8, replace=False)
    assert t.fd_error(ids, h=1e-5) < 1e-5


def test_forces_include_boundary(workdir):
    t = open_tissue(workdir, include_boundary=True)
    rng = np.random.default_rng(3)
    ids = list(rng.choice(interior(t), 4, replace=False)) + list(rng.choice(boundary(t), 6, replace=False))
    assert t.fd_error(ids) < 1e-4


@pytest.mark.parametrize("Ly,method", [(22.0, "cgal"), (22.0, "images"), (27.0, "auto")])
def test_forces_periodic(workdir, Ly, method):
    t = periodic_tissue(workdir, Ly=Ly, heterotypic=True, method=method)
    E, F = t.energy_forces()
    assert np.abs(F.sum(axis=0)).max() < 1e-9 * np.abs(F).max() * len(F)   # no external forces: momentum conserved
    ids = np.random.default_rng(4).choice(len(t.sys), 8, replace=False)
    assert t.fd_error(ids) < 1e-5


def test_forces_per_type_parameters(workdir):
    """Cells of type 2 are stiffer, have a different perimeter modulus and junction tension."""
    t = periodic_tissue(workdir, Lx=22.0, Ly=25.0, heterotypic=True)
    t.pot.set_pair_type_params("vp", type=2, K=2.5, gamma=0.4, params={"lambda": -2.0})
    E, _ = t.energy_forces()
    m = t.sys.mesh
    types = np.array([t.sys[i].type for i in range(len(t.sys))])
    K = np.where(types == 2, 2.5, 1.0)
    G = np.where(types == 2, 0.4, 1.0)
    # junction energy with pair tensions: lambda_11 = -4, lambda_22 = -3.5, lambda_12 = -1 (pair values win)
    lam = {(1, 1): -4.0, (2, 2): -3.5, (1, 2): -1.0, (2, 1): -1.0}
    Ej = 0.0
    for i in range(m.size):
        c = m.cell_polygon(i)
        across = m.junction_neighbours(i)
        for k in range(len(c)):
            j = across[(k + 1) % len(c)]      # neighbour across the junction between corners k and k+1
            Ej += lam[(types[i], types[j])] * np.linalg.norm(c[(k + 1) % len(c)] - c[k])
    expected = np.sum(K / 2 * (m.areas - np.pi) ** 2 + G / 2 * m.perimeters**2) + Ej
    assert np.isclose(E, expected, rtol=1e-12)
    ids = np.random.default_rng(5).choice(len(t.sys), 8, replace=False)
    assert t.fd_error(ids) < 1e-5


def test_forces_centroid_cells(workdir):
    """Cells built from triangle centroids instead of circumcentres (not a Voronoi tessellation)."""
    t = periodic_tissue(workdir, Lx=22.0, Ly=25.0, heterotypic=True, centroid=True)
    m = t.sys.mesh
    assert np.isclose(m.areas.sum(), 22.0 * 25.0, rtol=1e-12)
    r = t.sys.positions
    tri = m.triangles
    i = int(tri[0, 0])
    corners = m.cell_polygon(i)
    # every corner of a cell is the centroid of a triangle that contains the cell centre
    for c in corners:
        found = False
        for f in tri[np.any(tri == i, axis=1)]:
            p = r[f] - r[i]
            p -= np.array([22.0, 25.0, 1e300]) * np.rint(p / [22.0, 25.0, 1e300])
            found |= np.allclose(r[i] + p.mean(axis=0), c)
        assert found
    ids = np.random.default_rng(6).choice(len(t.sys), 8, replace=False)
    assert t.fd_error(ids) < 1e-5


# ------------------------------------------------------------------- periodic meshes


@pytest.mark.parametrize("Ly", [22.0, 29.0])
def test_periodic_mesh_topology(workdir, Ly):
    t = periodic_tissue(workdir, n=200, Ly=Ly)
    m = t.sys.mesh
    V, E, F = m.size, m.num_edges, m.num_faces
    assert (V, E, F) == (200, 600, 400)                       # triangulation of a torus: V - E + F = 0
    assert m.triangles.shape == (400, 3)
    assert np.isclose(m.areas.sum(), 22.0 * Ly, rtol=1e-12)   # cells tile the box
    assert np.isclose(np.mean([len(m.neighbours(i)) for i in range(V)]), 6.0)
    assert all(not b for b in m.boundary)


def test_cgal_and_images_agree(workdir):
    neighbours = {}
    for method in ("cgal", "images"):
        t = periodic_tissue(workdir, n=300, Lx=30.0, Ly=30.0, seed=11, method=method)
        neighbours[method] = [set(t.sys.mesh.neighbours(i)) for i in range(300)]
        del t
        gc.collect()
    assert neighbours["cgal"] == neighbours["images"]


def test_cgal_requires_square_box(workdir):
    with pytest.raises(RuntimeError):
        periodic_tissue(workdir, Lx=22.0, Ly=27.0, method="cgal")


def test_unknown_periodic_method(workdir):
    with pytest.raises(RuntimeError):
        periodic_tissue(workdir, method="voronoi")


def test_cell_polygons_are_unwrapped(workdir):
    t = periodic_tissue(workdir, n=120, Lx=20.0, Ly=24.0)
    m = t.sys.mesh
    r = t.sys.positions
    for i in range(m.size):
        c = m.cell_polygon(i)
        assert np.linalg.norm(c - r[i], axis=1).max() < 5.0     # no corner is wrapped to the far side of the box
        x, y = c[:, 0], c[:, 1]
        area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
        assert np.isclose(area, m.areas[i], rtol=1e-10)           # counterclockwise polygon with the cell's area


# ----------------------------------------------------------- hexagonal lattice (analytic)


@pytest.mark.parametrize("a", [1.9, 2.0])
def test_hexagonal_lattice(workdir, a):
    K, gamma, lam, A0 = 1.0, 1.0, -3.0, np.pi
    x, y, Lx, Ly = hexagonal_lattice(8, 8, a)
    write_cells(workdir / "hex.dat", x, y, A0=A0)
    t = Tissue(workdir / "hex.dat", (Lx, Ly, 10.0), True, K=K, gamma=gamma, lam=lam, compute_stress=True)
    E, F = t.energy_forces()
    A = np.sqrt(3.0) / 2.0 * a**2       # area of a regular hexagon in a triangular lattice with spacing a
    P = 2.0 * np.sqrt(3.0) * a          # its perimeter
    m = t.sys.mesh
    assert np.allclose(m.areas, A, rtol=1e-12)
    assert np.allclose(m.perimeters, P, rtol=1e-12)
    assert np.isclose(E, 64 * (K / 2 * (A - A0) ** 2 + gamma / 2 * P**2 + lam * P), rtol=1e-12)
    assert np.abs(F).max() < 1e-10
    # Isotropic cell stress: sigma = [K (A - A0) + P (Gamma P + lambda) / (2 A)] I
    s = np.array([[p.stress[0, 0], p.stress[0, 1], p.stress[1, 1]] for p in (t.sys[i] for i in range(len(t.sys)))])
    expected = K * (A - A0) + P * (gamma * P + lam) / (2 * A)
    assert np.allclose(s[:, 0], expected, rtol=1e-10)
    assert np.allclose(s[:, 2], expected, rtol=1e-10)
    assert np.abs(s[:, 1]).max() < 1e-10


def test_stress_is_virial_of_cell(workdir):
    """Sum of A_i tr(sigma_i) equals dE/d epsilon for a uniform dilation r -> (1 + epsilon) r of the tissue.

    Cell corners (circumcentres) move affinely with cell centres only under similarity
    transformations, so the check uses a uniform dilation of positions and of the box.
    """
    L = 18.0
    t = periodic_tissue(workdir, n=100, Lx=L, Ly=L, compute_stress=True)
    t.energy_forces()
    m = t.sys.mesh
    virial = sum(np.trace(t.sys[i].stress) * m.areas[i] for i in range(len(t.sys)))
    neigh = [set(m.neighbours(i)) for i in range(len(t.sys))]
    eps = 1e-6
    energies = []
    for sign in (1, -1):
        sub = workdir / f"dilation{sign}"
        sub.mkdir()
        r = t.sys.positions * (1 + sign * eps)
        write_cells(sub / "cells.dat", r[:, 0], r[:, 1])
        s = Tissue(sub / "cells.dat", (L * (1 + sign * eps), L * (1 + sign * eps), 10.0), True, lam=-5.7)
        assert [set(s.sys.mesh.neighbours(i)) for i in range(len(s.sys))] == neigh
        energies.append(s.energy_forces()[0])
        del s
        gc.collect()
    assert np.isclose(virial, (energies[0] - energies[1]) / (2 * eps), rtol=1e-6)


# ------------------------------------------------------------------------- dynamics


def test_periodic_dynamics(workdir):
    n, A0 = 144, np.pi
    L = np.sqrt(n * A0)
    x, y = random_centres(n, L, L, 7)
    write_cells(workdir / "cells.dat", x, y)
    msg = samos.Messenger("messages.msg")
    sys = samos.System("cells.dat", samos.Box(L, L, 10.0), msg, periodic=True)
    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, triangulation=True)
    cons = samos.Constrainer(sys)
    cons.add("plane")
    pot = samos.Potential(sys)
    pot.add_pair("vp", nlist, K=1.0, gamma=1.0, params={"lambda": -4.0 * np.sqrt(A0)})
    pot.add_external("self_propulsion", alpha=1.0)
    im = samos.IntegratorManager(sys, cons, pot, None, nlist)
    im.set_dt(0.01)
    im.add("brownian_pos", seed=1, mu=1.0)
    im.add("brownian_align", seed=2, nu=1.0)
    sim = samos.Simulation(sys, im, cons, pot, None, nlist)
    before = [set(sys.mesh.neighbours(i)) for i in range(n)]
    sim.run(1000, verbose=False)
    m = sys.mesh
    assert (m.size, m.num_edges, m.num_faces) == (n, 3 * n, 2 * n)
    assert np.isclose(m.areas.sum(), L * L, rtol=1e-12)
    assert np.all(np.abs(sys.positions[:, :2]) <= L / 2 + 1e-12)
    # in the fluid phase (p0 = 4 > 3.81) cells exchange neighbours (T1 transitions)
    assert sum(set(m.neighbours(i)) != before[i] for i in range(n)) > n // 2


# ------------------------------------------------------------------------------ VTP


def read_vtp(path):
    """Parse an ASCII VTP file into a dictionary of numpy arrays, checking sizes."""
    root = ET.parse(path).getroot()
    assert root.get("type") == "PolyData"
    piece = root.find("./PolyData/Piece")
    out = {"npoints": int(piece.get("NumberOfPoints")), "nlines": int(piece.get("NumberOfLines")),
           "npolys": int(piece.get("NumberOfPolys")), "point": {}, "cell": {}, "field": {}}

    def arrays(node):
        res = {}
        for da in [] if node is None else node.findall("DataArray"):
            assert da.get("format") == "ascii"
            vals = np.array((da.text or "").split(), dtype=float)
            nc = int(da.get("NumberOfComponents", "1"))
            res[da.get("Name")] = vals.reshape(-1, nc) if nc > 1 else vals
        return res

    out["field"] = arrays(root.find("./PolyData/FieldData"))
    out["point"] = arrays(piece.find("PointData"))
    out["cell"] = arrays(piece.find("CellData"))
    out["points"] = arrays(piece.find("Points"))["Points"]
    for tag in ("Lines", "Polys"):
        c = arrays(piece.find(tag))
        out[tag] = (c.get("connectivity", np.array([])).astype(int), c.get("offsets", np.array([])).astype(int))
    assert out["points"].shape == (out["npoints"], 3)
    for v in out["point"].values():
        assert len(v) == out["npoints"]
    for v in out["cell"].values():
        assert len(v) == out["nlines"] + out["npolys"]
    assert len(out["Lines"][1]) == out["nlines"] and len(out["Polys"][1]) == out["npolys"]
    for conn, _ in (out["Lines"], out["Polys"]):
        assert conn.size == 0 or (conn.min() >= 0 and conn.max() < out["npoints"])
    return out


def polygons(vtp):
    conn, off = vtp["Polys"]
    return np.split(conn, off[:-1])


def run_with_dumps(workdir, periodic, steps=100):
    if periodic:
        n, A0 = 100, np.pi
        Lx, Ly = np.sqrt(n * A0) * 1.2, np.sqrt(n * A0) / 1.2
        x, y = random_centres(n, Lx, Ly, 5)
        write_cells(workdir / "cells.dat", x, y, types=1 + np.arange(n) % 2)
        t = Tissue(workdir / "cells.dat", (Lx, Ly, 10.0), True, lam=-3.8 * np.sqrt(A0), compute_stress=True)
    else:
        t = open_tissue(workdir, compute_stress=True)
    cons = samos.Constrainer(t.sys)
    cons.add("plane")
    im = samos.IntegratorManager(t.sys, cons, t.pot, None, t.nlist)
    im.set_dt(0.01)
    im.add("brownian_pos", group="all" if periodic else "internal", seed=1, mu=1.0)
    sim = samos.Simulation(t.sys, im, cons, t.pot, None, t.nlist)
    dumps = [samos.Dump(t.sys, "particles", t.nlist, type="vtp", freq=50, include_mesh=True),
             samos.Dump(t.sys, "cells", t.nlist, type="vtp", freq=50, dual=True)]
    for d in dumps:
        sim.add_dump(d)
    sim.run(steps, verbose=False)
    # write the final state once more so it can be compared with the current mesh
    t.energy_forces()
    for d in dumps:
        d.dump(steps)
    return t


@pytest.mark.parametrize("periodic", [True, False])
def test_vtp_output(workdir, periodic):
    t = run_with_dumps(workdir, periodic)
    m = t.sys.mesh
    N = len(t.sys)
    box = t.sys.box

    # ParaView collections list all snapshots with their times
    for name in ("particles", "cells"):
        ds = ET.parse(workdir / f"{name}.pvd").getroot().findall("./Collection/DataSet")
        assert [float(d.get("timestep")) for d in ds] == [0.0, 0.5, 1.0]
        assert [d.get("file") for d in ds] == [f"{name}_{s:010d}.vtp" for s in (0, 50, 100)]

    # Particles with the mesh: points are particles (plus periodic images), lines are edges, polygons triangles
    p = read_vtp(workdir / "particles_0000000100.vtp")
    assert np.isclose(p["field"]["TimeValue"][0], 1.0)
    assert np.allclose(p["field"]["BoxSize"].ravel(), [box.lx, box.ly, box.lz])
    primary = p["point"]["Image"] == 0
    assert primary.sum() == N
    assert np.allclose(p["points"][primary], t.sys.positions)
    assert np.array_equal(p["point"]["Id"][primary], np.arange(N))
    assert np.allclose(p["point"]["DualArea"][primary], m.areas)
    assert p["nlines"] == m.num_edges and p["npolys"] == m.num_faces
    kind = p["cell"]["Kind"]
    assert np.all(kind[: p["nlines"]] == 2) and np.all(kind[p["nlines"]:] == 3)
    tri_area = p["cell"]["Area"][kind == 3]
    if periodic:
        assert (~primary).sum() > 0
        assert np.isclose(tri_area.sum(), box.lx * box.ly, rtol=1e-12)
        # images carry the data of their particle and sit exactly one box length away
        ids = p["point"]["Id"].astype(int)
        d = p["points"][~primary] - t.sys.positions[ids[~primary]]
        shift = d[:, :2] / [box.lx, box.ly]
        assert np.allclose(shift, np.rint(shift), atol=1e-12) and np.all(np.abs(np.rint(shift)).sum(axis=1) > 0)
        assert np.allclose(p["point"]["Type"][~primary], p["point"]["Type"][ids[~primary]])
    # no line or triangle stretches across the box
    pts = p["points"]
    conn, off = p["Lines"]
    seg = pts[conn[0::2]] - pts[conn[1::2]]
    assert np.allclose(np.linalg.norm(seg, axis=1), p["cell"]["Length"][kind == 2])
    for poly, area in zip(polygons(p), tri_area):
        xy = pts[poly][:, :2]
        signed = 0.5 * np.sum(xy[:, 0] * np.roll(xy[:, 1], -1) - np.roll(xy[:, 0], -1) * xy[:, 1])
        assert np.isclose(signed, area, rtol=1e-9)    # counterclockwise and unwrapped

    # Cells (dual mesh): one polygon per cell with the cell's area and perimeter
    c = read_vtp(workdir / "cells_0000000100.vtp")
    ids = c["cell"]["Id"].astype(int)
    if periodic:
        assert c["npolys"] == N
    assert np.allclose(c["cell"]["Area"], m.areas[ids], rtol=1e-12)
    assert np.allclose(c["cell"]["Perimeter"], m.perimeters[ids], rtol=1e-12)
    assert np.allclose(c["cell"]["ShapeIndex"], m.perimeters[ids] / np.sqrt(m.areas[ids]))
    assert np.allclose(c["cell"]["Centre"], t.sys.positions[ids])
    assert np.abs(c["cell"]["Stress"]).max() > 0
    for poly, i in zip(polygons(c), ids):
        assert np.allclose(c["points"][poly], m.cell_polygon(i))


def test_vtp_readable_by_vtk(workdir):
    vtk = pytest.importorskip("vtk")
    run_with_dumps(workdir, periodic=True, steps=50)
    for name in ("particles_0000000050.vtp", "cells_0000000050.vtp"):
        reader = vtk.vtkXMLPolyDataReader()
        reader.SetFileName(str(workdir / name))
        reader.Update()
        assert reader.GetErrorCode() == 0
        mine = read_vtp(workdir / name)
        out = reader.GetOutput()
        assert out.GetNumberOfPoints() == mine["npoints"]
        assert out.GetNumberOfPolys() == mine["npolys"]
        assert out.GetNumberOfLines() == mine["nlines"]
        assert out.GetCellData().GetNumberOfArrays() == len(mine["cell"])


def test_vtp_rejects_compression(workdir):
    t = periodic_tissue(workdir)
    with pytest.raises(RuntimeError):
        samos.Dump(t.sys, "bad", t.nlist, type="vtp", compress=True)
