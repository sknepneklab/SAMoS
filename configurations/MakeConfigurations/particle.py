# * *************************************************************
# *  
# *   Soft Active Mater on Surfaces (SAMoS)
# *   
# *   Author: Rastko Sknepnek
# *  
# *   Division of Physics
# *   School of Engineering, Physics and Mathematics
# *   University of Dundee
# *   
# *   (c) 2013, 2014
# * 
# *   School of Science and Engineering
# *   School of Life Sciences 
# *   University of Dundee
# * 
# *   (c) 2015
# * 
# *   Author: Silke Henkes
# * 
# *   Department of Physics 
# *   Institute for Complex Systems and Mathematical Biology
# *   University of Aberdeen  
# * 
# *   (c) 2014, 2015
# *  
# *   This program cannot be used, copied, or modified without
# *   explicit written permission of the authors.
# * 
# * ***************************************************************

# Base class for Python particle and the writer of JSON configurations (shared by all generators).
#
# Generators write a JSON configuration (one file with the box, particles, bonds, angles and
# the boundary of tissues; see the README of SAMoS) if the output file name ends in .json,
# otherwise the legacy text format.

import numpy as np


class Particle:
  
  def __init__(self, idx, tp=1, R=1.0, l=1.0, mass = 1.0):
    self.idx = idx
    self.tp = tp
    self.R = R
    self.mass = mass
    self.r = [0.0,0.0,0.0]
    self.v = [0.0,0.0,0.0]
    self.f = [0.0,0.0,0.0]
    self.n = [0.0,0.0,0.0]
    self.l = l
    self.omega = 0.0


def bounding_box(particles, margin=2.0, min_length=10.0):
  """A box centred at the origin that contains all particles (with a margin around them)."""
  r = np.array([p.r for p in particles], dtype=float).reshape(-1, 3)
  R = max(float(p.R) for p in particles)
  half = np.max(np.abs(r), axis=0) + R + margin
  return tuple(float(max(2.0*h, min_length)) for h in half)


def write_json(filename, particles, box=None, periodic=False, bonds=None, angles=None,
               boundary_neighbours=None, metadata=None):
  """Write a SAMoS JSON configuration.

  particles: Particle objects (fields idx, tp, R, r, v, n, l, mass, omega). Optional attributes 
     are written as well: boundary and in_tissue (tissues), A0 (native area), molecule, N (normal).
  box: box lengths (Lx, Ly, Lz); by default the smallest box (with a margin) that contains all particles
  bonds: pairs of particle ids, angles: triples (i, j, k) with j in the middle
  boundary_neighbours: pairs of ids of neighbouring boundary particles (tissues)
  metadata: dict stored in the file (e.g., the parameters used to build the configuration)
  """
  import samos      # validates the configuration; requires the SAMoS Python package
  if box is None:
    box = bounding_box(particles)
  conf = samos.Configuration(box=box, periodic=periodic, metadata=metadata)
  ps = sorted(particles, key=lambda p: p.idx)
  if [p.idx for p in ps] != list(range(len(ps))):
    raise ValueError("particle ids have to be 0, 1, ..., N-1")
  fields = dict(r=[p.r for p in ps], type=[p.tp for p in ps], radius=[p.R for p in ps],
                v=[p.v for p in ps], n=[p.n for p in ps], length=[p.l for p in ps],
                mass=[getattr(p, 'mass', 1.0) for p in ps], omega=[p.omega for p in ps])
  optional = {'boundary': 'boundary', 'in_tissue': 'in_tissue', 'A0': 'A0', 'molecule': 'molecule', 'N': 'normal'}
  for attr, key in optional.items():
    if any(hasattr(p, attr) for p in ps):
      if not all(hasattr(p, attr) for p in ps):
        raise ValueError("either all or no particles need attribute " + attr)
      fields[key] = [getattr(p, attr) for p in ps]
  if 'boundary' in fields:
    fields['boundary'] = np.asarray(fields['boundary']).astype(bool)
  if 'in_tissue' in fields:
    fields['in_tissue'] = np.asarray(fields['in_tissue']).astype(bool)
  conf.add_particles(**fields)
  if bonds is not None and len(bonds) > 0:
    conf.add_bonds(np.asarray(bonds, dtype=int).reshape(-1, 2))
  if angles is not None and len(angles) > 0:
    conf.add_angles(np.asarray(angles, dtype=int).reshape(-1, 3))
  if boundary_neighbours is not None:
    conf.add_boundary_neighbours(np.asarray(boundary_neighbours, dtype=int).reshape(-1, 2))
  conf.drop_defaults()
  conf.write(filename)
  return conf
