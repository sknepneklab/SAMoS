#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file doc_tutorial_examples_cells_fixed_cells_fixed.conf."""

import samos

# * ***************************************************************************
# *
# *  Copyright (C) 2013-2016 University of Dundee
# *  All rights reserved.
# *
# *  This file is part of SAMoS (Soft Active Matter on Surfaces) program.
# *
# *  SAMoS is free software; you can redistribute it and/or modify
# *  it under the terms of the GNU General Public License as published by
# *  the Free Software Foundation; either version 2 of the License, or
# *
# *  (at your option) any later version.
# *  SAMoS is distributed in the hope that it will be useful,
# *  but WITHOUT ANY WARRANTY; without even the implied warranty of
# *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# *  GNU General Public License for more details.
# *
# *  You should have received a copy of the GNU General Public License
# *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
# *
# * ****************************************************************************/

# Example for fixed boundaries with no division. This might be the simplest case.

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')
msg.add_config_file('configuration', 'json')

# box is cubic with size 100x100x10
box = samos.Box(100.0, 100.0, 10.0)

# We read in particle positions
sys = samos.System('fixed.input', box, msg)

# Read boundary connectivity
sys.read_cell_boundary('fixed.boundary')

# max_perimeter and max_edge_len refer to the triangulation faces and edges.
# The triangulation flag indicates that our particles are vertices of a mesh and we are running a cell simulation.
# The static_boundary flag prohibits the addition of new boundary particles which is required when, for example,
# the cells grow and divide. In this case we don't need this flag since the boundary forms a dense fixed ring and
# so the criteria for adding additional boundary particles will never be satisfied.
nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, build_faces=True, max_perimeter=30.0, max_edge_len=20.0, triangulation=True, static_boundary=True)

# We constrain all particles to move only in the xy plane.
constraints = samos.Constrainer(sys)
constraints.add('plane', unlimited=True)

# Cell potential
# K is the area term stiffness, gamma is the perimeter stiffness
# lambda is the junction tension
pot = samos.Potential(sys)
pot.add_pair('vp', nlist, params={'K': 1.0, 'gamma': 1.0, 'lambda': -5.7})

# Usually set boundary line tension and bending to stabilize the system but there is no need here.
# pot.add_pair('line_tension', nlist, params={'lambda': 0.4})
# pot.add_pair('boundary_bending', nlist, kappa=0.1)

# Soft repulsion between cell centres as well as boundary particles.
# In this simulation the boundary is made up of a high density of boundary particles.
# Soft repulsion between cell centres and the boundary particles then constrains the particles inside.
# A side effect of the high number of boundary particles is that cells at the boundary have well
# rounded exterior sides.
# k sets the strength of the interaction and a is the radius.
pot.add_pair('soft', nlist, k=10.0, a=1.0)

# Logging of simple metrics
logs = []
logs.append(samos.Logger(sys, 'cell.log', potential=pot, freq=100, size=True, area=True, avg_perim=True, vp_energy=True))

# .vtp file for the cell centres, boundary particles and delaunay triangulation.
dumps = []
dumps.append(samos.Dump(sys, 'cell', nlist, type='vtp', start=0, freq=100, include_mesh=True, multi=True))
# .vtp file for the polygonal cell shapes
dumps.append(samos.Dump(sys, 'cell_dual', nlist, type='vtp', start=0, freq=100, multi=True, dual=True))
# Data dump. Has extension '.dat' .
dumps.append(samos.Dump(sys, 'cell', nlist, type='full', start=0, freq=100, multi=True, id=True, tp=True, boundary=True, coordinate=True, velocity=True, force=True, director=True, area=True, cell_area=True, cell_perim=True, keys=True))
# Faces files can be used to reconstruct the triangulation and the polygonal mesh in python for analysis.
dumps.append(samos.Dump(sys, 'faces', nlist, type='face', start=0, freq=100, multi=True))

# Adding the activity to the non-boundary particles only. Alpha is v0 the activity parameter.
pot.add_external('self_propulsion', alpha=1.2, exclude_boundary=True)

# Running the simulation
#

# Some groups are created automatically including 'all', 'tissue', 'boundary', 'internal' and 'environment'.
# Setting group to 'internal' means that although the cells still feel the effect of the boundary particles
# they are not updated during the integration step. In other words the boundary is fixed.
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.01)
integrators.add('brownian_pos', group='internal', seed=1, mu=1.0)

# Update the director we use another integrator with a bit of rotational noise
integrators.add('brownian_align', seed=0, nu=0.1)

sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(10000)

