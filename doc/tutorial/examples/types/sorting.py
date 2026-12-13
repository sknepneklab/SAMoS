#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file doc_tutorial_examples_types_sorting.conf."""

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

# Example for cell types and cell sorting

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')
msg.add_config_file('configuration', 'json')

# box is cubic with size 100x100x10
box = samos.Box(100.0, 100.0, 10.0)

# We read in particle positions
sys = samos.System('epi.input', box, msg)

# Read boundary connectivity
sys.read_cell_boundary('epi.boundary')

# max_perimeter and max_edge_len refer to the triangulation faces and edges.
# The triangulation flag indicates that our particles are vertices of a mesh and we are running a cell simulation.
nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, build_faces=True, max_perimeter=30.0, max_edge_len=20.0, triangulation=True)

# We constrain all particles to move only on the xy plane.
constraints = samos.Constrainer(sys)
constraints.add('plane', unlimited=True)

# Cell potential
# K is the area term stiffness, gamma is the perimeter stiffness
# lambda is the junction tension
#
pot = samos.Potential(sys)
pot.add_pair('vp', nlist, params={'K': 1.0, 'gamma': 1.0, 'lambda': -6.3})

# There are three types of particles in the simulation. Type 1 corresponds to boundary particles
# and not cells while types 2 and 3 correspond to cell types with different parameters.

# Set lambda between types so that type 2 and type 3 cell contacts are costly
# This line just overwrites the values of lambda for contacts between cells of type 2 and those of type 3
# Cell types are set in the input file and must be a range starting from 1. I chose to set the boundary
# particles to a distinct type, 1, and then the two types of cells are types 2 and 3.
# There is no type 0.
#
# Each line overwrites lambda for one pair of types. If it not overwritten the default value is used as set
# on the "pair_potential vp" line above.
# pot.set_pair_params('vp', params={'type_1': 1, 'type_2': 1, 'lambda': -0.5})
# pot.set_pair_params('vp', params={'type_1': 1, 'type_2': 2, 'lambda': -6.5})
# pot.set_pair_params('vp', params={'type_1': 1, 'type_2': 3, 'lambda': -6.5})

pot.set_pair_params('vp', params={'type_1': 2, 'type_2': 3, 'lambda': -5.8})
# pot.set_pair_params('vp', params={'type_1': 2, 'type_2': 2, 'lambda': -6.5})
# pot.set_pair_params('vp', params={'type_1': 3, 'type_2': 3, 'lambda': -6.5})

# line tension only applies to the particles that are on the boundary
pot.add_pair('line_tension', nlist, params={'lambda': 2.0})
pot.add_pair('boundary_bending', nlist, kappa=0.1)

# Soft repulsion at reasonable distance
pot.add_pair('soft', nlist, k=10.0, a=0.5)

# frequent logging of simple metrics
logs = []
logs.append(samos.Logger(sys, 'cell.log', potential=pot, freq=100, size=True, area=True, avg_perim=True, vp_energy=True))

# Set freq=100 for these four lines if you want to see the dynamics on shorter timescales
#
# .vtp file for the cell centres, boundary particles and delaunay triangulation.
dumps = []
dumps.append(samos.Dump(sys, 'cell', nlist, type='vtp', start=0, freq=1000, include_mesh=True, multi=True))
# .vtp file for the polygonal cell shapes
dumps.append(samos.Dump(sys, 'cell_dual', nlist, type='vtp', start=0, freq=1000, multi=True, dual=True))
# Data dump. Has extension '.dat' .
dumps.append(samos.Dump(sys, 'cell', nlist, type='full', start=0, freq=1000, multi=True, id=True, tp=True, boundary=True, coordinate=True, velocity=True, force=True, director=True, area=True, cell_area=True, cell_perim=True, keys=True))
# Faces files can be used to reconstruct the triangulation and the polygonal mesh in python for analysis.
dumps.append(samos.Dump(sys, 'faces', nlist, type='face', start=0, freq=1000, multi=True))

# Running the simulation
# Such a low timestep won't be necessary

# Instead of activity we just have an uncorrelated random noise
# Sorting experiments with activity instead are similarly interesting
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.01)
integrators.add('brownian_pos', group='all', seed=1, mu=1.0, temperature_control='constant', min_val=0.02)

sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(50000)

