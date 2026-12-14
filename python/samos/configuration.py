"""JSON configurations: initial conditions of SAMoS simulations in a single file.

A configuration holds the box, particles, bonds, angles and the connectivity of
the boundary of tissues. The format is described in ``src/system/configuration.hpp``
and in the README. A minimal document::

    {
      "format": "samos",
      "schema_version": 1,
      "box": {"lengths": [20.0, 20.0, 10.0], "periodic": true},
      "particles": [{"id": 0, "r": [0.0, 0.0, 0.0]}, {"id": 1, "r": [1.0, 0.0, 0.0]}]
    }

Build one in Python::

    conf = samos.Configuration(box=(20.0, 20.0, 10.0), periodic=True)
    ids = conf.add_particles(r=xy, n=directors, type=1)     # arrays of positions (n x 2 or n x 3), ...
    conf.add_bonds(np.column_stack([ids[:-1], ids[1:]]))
    conf.write("polymer.json")

    sys = samos.System("polymer.json", messenger=msg)

Files in the legacy text format (particles, bonds, angles and boundary files) are
converted with :func:`convert_legacy` or ``samos convert-input``.

Configurations are validated by the same (C++) code that reads them in a simulation.
"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Union

import numpy as np

from . import _samos

FORMAT = "samos"
SCHEMA_VERSION = 1

PathLike = Union[str, "os.PathLike[str]"]

# Particle fields: name -> kind ("vec" for three components, "ivec" for three integers)
_PARTICLE_FIELDS = {
    "type": "int",
    "radius": "float",
    "v": "vec",
    "n": "vec",
    "normal": "vec",
    "omega": "float",
    "length": "float",
    "image": "ivec",
    "parent": "int",
    "mass": "float",
    "molecule": "int",
    "A0": "float",
    "default_A0": "float",
    "age": "float",
    "boundary": "bool",
    "in_tissue": "bool",
    "shape": "vec",      # semi-axes (a, b, c) of an ellipsoid along its body axes x, y, z
    "q": "quat",         # orientation of the body frame: unit quaternion (w, x, y, z)
}


# Native area of a particle without the A0 field: pi radius^2 (with the value of pi used by the C++ code)
_PI_DEFAULT_AREA = 3.14159265359

# Defaults of particle fields that do not depend on other fields
_PARTICLE_DEFAULTS = {
    "type": 1,
    "radius": 1.0,
    "v": [0.0, 0.0, 0.0],
    "n": [1.0, 0.0, 0.0],
    "normal": [0.0, 0.0, 0.0],
    "omega": 0.0,
    "length": 1.0,
    "image": [0, 0, 0],
    "parent": -1,
    "mass": 1.0,
    "age": 0.0,
}


def _vectors(value, n: int, name: str, integer: bool = False) -> np.ndarray:
    """Broadcast `value` to an (n, 3) array; (n, 2) arrays (or 2-vectors) get z = 0."""
    a = np.asarray(value, dtype=np.int64 if integer else float)
    if a.ndim == 1:
        a = np.broadcast_to(a, (n, a.shape[0]))
    if a.ndim != 2 or a.shape[0] != n or a.shape[1] not in (2, 3):
        raise ValueError(f"{name}: expected {n} vectors with 2 or 3 components, got an array of shape {np.shape(value)}")
    if a.shape[1] == 2:
        a = np.column_stack([a, np.zeros(n, dtype=a.dtype)])
    if not integer and not np.all(np.isfinite(a)):
        raise ValueError(f"{name}: values have to be finite")
    return a


def _scalars(value, n: int, name: str, kind: str) -> list:
    dtype = {"int": np.int64, "float": float, "bool": bool}[kind]
    a = np.asarray(value)
    if kind == "bool" and a.dtype != bool:
        raise ValueError(f"{name}: expected True/False values")
    a = np.broadcast_to(a.astype(dtype), (n,)) if a.ndim == 0 else a.astype(dtype)
    if a.shape != (n,):
        raise ValueError(f"{name}: expected {n} values, got an array of shape {np.shape(value)}")
    if kind == "float" and not np.all(np.isfinite(a)):
        raise ValueError(f"{name}: values have to be finite")
    return a.tolist()


def _records_json(key: str, records: List[Any]) -> str:
    """JSON array with one record per line (compact and easy to diff)."""
    if not records:
        return f'  "{key}": []'
    body = ",\n    ".join(json.dumps(r, separators=(",", ":"), allow_nan=False) for r in records)
    return f'  "{key}": [\n    {body}\n  ]'


class Configuration:
    """A SAMoS JSON configuration (box, particles, bonds, angles, boundary connectivity).

    Records are stored as plain Python objects that follow the JSON schema, so they can
    also be edited directly (``conf.particles[0]["type"] = 2``).
    """

    def __init__(self, box: Sequence[float], periodic: bool = False, metadata: Optional[Dict[str, Any]] = None):
        box = [float(x) for x in box]
        if len(box) != 3 or min(box) <= 0:
            raise ValueError("box: expected three positive lengths (Lx, Ly, Lz)")
        self.box = box
        self.periodic = bool(periodic)
        self.num_types: Dict[str, int] = {}
        self.particles: List[Dict[str, Any]] = []
        self.bonds: List[Dict[str, Any]] = []
        self.angles: List[Dict[str, Any]] = []
        self.boundary_neighbours: List[List[int]] = []
        self.has_bonds = False
        self.has_angles = False
        self.has_boundary_neighbours = False
        self.metadata: Dict[str, Any] = dict(metadata or {})

    # ------------------------------------------------------------------ building

    def __len__(self) -> int:
        return len(self.particles)

    def add_particles(self, r, **fields) -> np.ndarray:
        """Add particles at positions `r` (an n x 3 or n x 2 array; z = 0 for n x 2).

        Other fields (see the module documentation) are scalars, which apply to all new
        particles, or arrays with one value (vector) per particle, e.g.
        ``add_particles(r, type=types, n=directors, A0=np.pi, boundary=False)``.
        Returns the ids of the new particles.
        """
        r = np.asarray(r, dtype=float)
        if r.ndim == 1:
            r = r[None, :]
        n = r.shape[0]
        r = _vectors(r, n, "r")
        unknown = set(fields) - set(_PARTICLE_FIELDS)
        if unknown:
            raise TypeError(f"unknown particle field(s): {', '.join(sorted(unknown))}; "
                            f"known fields: {', '.join(_PARTICLE_FIELDS)}")
        columns = {}
        for name, value in fields.items():
            if value is None:
                continue
            kind = _PARTICLE_FIELDS[name]
            if kind == "quat":
                q = np.asarray(value, dtype=float)
                q = np.broadcast_to(q, (n, 4)) if q.ndim == 1 else q
                if q.shape != (n, 4) or not np.all(np.isfinite(q)):
                    raise ValueError(f"q: expected {n} quaternions (w, x, y, z), got an array of shape {np.shape(value)}")
                norm = np.linalg.norm(q, axis=1)
                if np.any(norm < 1e-8):
                    raise ValueError("q: quaternions cannot have zero length")
                columns[name] = (q / norm[:, None]).tolist()
            elif kind in ("vec", "ivec"):
                columns[name] = _vectors(value, n, name, integer=(kind == "ivec")).tolist()
            else:
                columns[name] = _scalars(value, n, name, kind)
        start = len(self.particles)
        for k in range(n):
            rec = {"id": start + k, "r": r[k].tolist()}
            for name, col in columns.items():
                rec[name] = col[k]
            self.particles.append(rec)
        return np.arange(start, start + n)

    def add_particle(self, r, **fields) -> int:
        """Add a single particle (see :meth:`add_particles`). Returns its id."""
        return int(self.add_particles(np.asarray(r, dtype=float)[None, :], **fields)[0])

    def _add_bonded(self, records: list, members, size: int, type, exclude, name: str) -> np.ndarray:
        m = np.asarray(members, dtype=np.int64)
        if m.ndim == 1 and m.size == size:
            m = m[None, :]
        if m.ndim != 2 or m.shape[1] != size:
            raise ValueError(f"{name}: expected an array of shape (n, {size}) of particle ids")
        n = m.shape[0]
        types = _scalars(type, n, f"{name} type", "int")
        excl = _scalars(np.asarray(exclude, dtype=bool), n, f"{name} exclude", "bool")
        start = len(records)
        for k in range(n):
            rec = {"id": start + k, "type": types[k], "particles": m[k].tolist()}
            if not excl[k]:
                rec["exclude"] = False
            records.append(rec)
        return np.arange(start, start + n)

    def add_bonds(self, pairs, type=1, exclude=True) -> np.ndarray:
        """Add bonds between pairs of particles (n x 2 array of ids). Returns bond ids.

        If `exclude` is true (default), bonded particles do not interact through pair potentials.
        """
        self.has_bonds = True
        return self._add_bonded(self.bonds, pairs, 2, type, exclude, "bonds")

    def add_angles(self, triples, type=1, exclude=True) -> np.ndarray:
        """Add angles (n x 3 array of ids; the middle particle is the vertex). Returns angle ids."""
        self.has_angles = True
        return self._add_bonded(self.angles, triples, 3, type, exclude, "angles")

    def add_boundary_neighbours(self, pairs) -> None:
        """Connect boundary particles of a tissue (n x 2 array of ids of neighbouring boundary particles)."""
        m = np.asarray(pairs, dtype=np.int64)
        if m.ndim == 1 and m.size == 2:
            m = m[None, :]
        if m.ndim != 2 or m.shape[1] != 2:
            raise ValueError("boundary_neighbours: expected an array of shape (n, 2) of particle ids")
        self.has_boundary_neighbours = True
        self.boundary_neighbours.extend(m.tolist())

    def drop_defaults(self) -> "Configuration":
        """Remove fields that have their default values (the system it describes does not change).

        Useful to keep hand-made or converted initial configurations short. Returns self.
        """
        for p in self.particles:
            for key, default in _PARTICLE_DEFAULTS.items():
                if key in p and p[key] == default:
                    del p[key]
            radius = p.get("radius", 1.0)
            if "A0" in p and "default_A0" not in p and p["A0"] == _PI_DEFAULT_AREA * radius * radius:
                del p["A0"]
            if "default_A0" in p and p["default_A0"] == p.get("A0", _PI_DEFAULT_AREA * radius * radius):
                del p["default_A0"]
            if "in_tissue" in p and "boundary" in p and p["in_tissue"]:
                del p["in_tissue"]      # in_tissue is true by default for particles with the boundary field
        # Without molecule ids, each particle is its own molecule
        if self.particles and all(p.get("molecule") == p["id"] for p in self.particles):
            for p in self.particles:
                del p["molecule"]
        for rec in self.bonds + self.angles:
            if rec.get("exclude") is True:
                del rec["exclude"]
            if rec.get("type") == 1:
                del rec["type"]
        # The number of types defaults to the largest type present
        largest = {"particles": max([p.get("type", 1) for p in self.particles], default=0),
                   "bonds": max([b.get("type", 1) for b in self.bonds], default=0),
                   "angles": max([a.get("type", 1) for a in self.angles], default=0)}
        for key in list(self.num_types):
            if self.num_types[key] == largest[key]:
                del self.num_types[key]
        return self

    # --------------------------------------------------------------- accessing

    def positions(self) -> np.ndarray:
        """Particle positions as an (n, 3) array (ordered by id)."""
        return np.array([p["r"] for p in sorted(self.particles, key=lambda p: p["id"])], dtype=float).reshape(-1, 3)

    def field(self, name: str, default=None) -> np.ndarray:
        """Values of a particle field (ordered by id); `default` for particles without it."""
        values = [p.get(name, default) for p in sorted(self.particles, key=lambda p: p["id"])]
        return np.array(values)

    # ---------------------------------------------------------------- JSON I/O

    def to_dict(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {
            "format": FORMAT,
            "schema_version": SCHEMA_VERSION,
            "box": {"lengths": list(self.box), "periodic": self.periodic},
        }
        if self.num_types:
            d["num_types"] = dict(self.num_types)
        d["particles"] = self.particles
        if self.has_bonds or self.bonds:
            d["bonds"] = self.bonds
        if self.has_angles or self.angles:
            d["angles"] = self.angles
        if self.has_boundary_neighbours or self.boundary_neighbours:
            d["boundary_neighbours"] = self.boundary_neighbours
        if self.metadata:
            d["metadata"] = self.metadata
        return d

    def to_json(self) -> str:
        """The configuration as a JSON document (one particle, bond, ... per line)."""
        d = self.to_dict()
        parts = []
        for key, value in d.items():
            if key in ("particles", "bonds", "angles", "boundary_neighbours"):
                parts.append(_records_json(key, value))
            else:
                parts.append(f'  "{key}": ' + json.dumps(value, separators=(",", ":"), allow_nan=False))
        return "{\n" + ",\n".join(parts) + "\n}\n"

    def validate(self, source: str = "configuration") -> None:
        """Check the configuration with the SAMoS reader. Raises RuntimeError on the first problem."""
        _samos.check_configuration(self.to_json(), source)

    def write(self, path: PathLike, validate: bool = True) -> None:
        """Write the configuration into a JSON file (after validating it, unless `validate` is False)."""
        text = self.to_json()
        if validate:
            _samos.check_configuration(text, os.fspath(path))
        path = Path(path)
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(text)
        os.replace(tmp, path)

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Configuration":
        """Build from a parsed JSON document (it is validated first)."""
        _samos.check_configuration(json.dumps(d, allow_nan=False), "configuration")
        box = d["box"]
        conf = cls(box["lengths"], box.get("periodic", False), d.get("metadata"))
        conf.num_types = dict(d.get("num_types", {}))
        conf.particles = [dict(p) for p in d["particles"]]
        conf.has_bonds = "bonds" in d
        conf.bonds = [dict(b) for b in d.get("bonds", [])]
        conf.has_angles = "angles" in d
        conf.angles = [dict(a) for a in d.get("angles", [])]
        conf.has_boundary_neighbours = "boundary_neighbours" in d
        conf.boundary_neighbours = [list(p) for p in d.get("boundary_neighbours", [])]
        return conf

    @classmethod
    def read(cls, path: PathLike) -> "Configuration":
        """Read (and validate) a JSON configuration file."""
        text = Path(path).read_text()
        _samos.check_configuration(text, os.fspath(path))
        return cls.from_dict(json.loads(text))

    def __repr__(self) -> str:
        return (f"Configuration(box={self.box}, periodic={self.periodic}, particles={len(self.particles)}, "
                f"bonds={len(self.bonds)}, angles={len(self.angles)}, "
                f"boundary_neighbours={len(self.boundary_neighbours)})")


def convert_legacy(particles: PathLike, box: Sequence[float], output: Optional[PathLike] = None,
                   periodic: bool = False, bonds: Optional[PathLike] = None, angles: Optional[PathLike] = None,
                   boundary: Optional[PathLike] = None, metadata: Optional[Dict[str, Any]] = None) -> Configuration:
    """Convert input files in the legacy text format into a JSON configuration.

    The files are read with the legacy readers of SAMoS, so the result describes exactly
    the system a simulation would set up from them.

    Args:
        particles: particle file (``keys: id type x y ...`` or the old column format)
        box: box lengths (Lx, Ly, Lz)
        output: if given, write the JSON configuration into this file
        periodic: periodic boundary conditions
        bonds, angles: bond and angle files
        boundary: boundary connectivity file of a tissue (``read_cell_boundary``)
        metadata: dict stored in the configuration
    """
    meta = {"converted_from": {"particles": os.fspath(particles)}}
    for key, value in (("bonds", bonds), ("angles", angles), ("boundary", boundary)):
        if value is not None:
            meta["converted_from"][key] = os.fspath(value)
    meta.update(metadata or {})
    with tempfile.TemporaryDirectory() as tmp:
        msg = _samos.Messenger(os.path.join(tmp, "convert.msg"))
        sys = _samos.System(os.fspath(particles), _samos.Box(*[float(x) for x in box]), msg, periodic=periodic)
        if bonds is not None:
            sys.read_bonds(os.fspath(bonds))
        if angles is not None:
            sys.read_angles(os.fspath(angles))
        if boundary is not None:
            sys.read_cell_boundary(os.fspath(boundary))
        text = sys.to_json(meta)
        del sys, msg
    conf = Configuration.from_dict(json.loads(text))
    if output is not None:
        conf.write(output)
    return conf


__all__ = ["Configuration", "convert_legacy", "FORMAT", "SCHEMA_VERSION"]
