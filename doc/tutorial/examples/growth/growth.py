#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file doc_tutorial_examples_growth_growth.conf."""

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

# Example of growing cells
# Division is implemented in a simple way (see tutorial) and new cells are "roughly" inserted into the
# system. Adding cells usually works fine however in some critial cases cells of extreme shape will cause a crash.
#
# We take some care in setting our parameters so that this introduction of new cells doesn't
# put too great a strain on the system. Lowering the timestep is the only completely reliable
# way to stabilise the simulation during division.

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')
msg.add_config_file('configuration', 'json')

# A really large box for growth
box = samos.Box(1000.0, 1000.0, 10.0)

# We read in particle positions
sys = samos.System('sfinal.input', box, msg)

# Read boundary connectivity
sys.read_cell_boundary('sfinal.boundary')

# max_perimeter and max_edge_len refer to the triangulation faces and edges.
# The triangulation flag indicates that our particles are vertices of a mesh and we are running a cell simulation.
nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, build_faces=True, max_perimeter=30.0, max_edge_len=20.0, triangulation=True)

# We constrain all particles to move only in the xy plane.
constraints = samos.Constrainer(sys)
constraints.add('plane', unlimited=True)

# Cell potential
# K is the area term stiffness, gamma is the perimeter stiffness
# lambda is the junction tension
#
# shape tensor p_0 = 3.1 with A_0 = pi
# We phase in the new forces in the system due to the introduction of the two new particles over
# 100 timesteps. No. timesteps = max_val/timestep
# This smoothes out the dynamics and prevents crashes in some cases.
pot = samos.Potential(sys)
pot.add_pair('vp', nlist, params={'K': 1.0, 'gamma': 1.0, 'lambda': -5.5, 'phase_in': 'linear', 'min_val': 0.0, 'max_val': 0.5})

# line tension only applies to the particles that are on the boundary
# those particles do not have a polygon assigned to them and are, as such,
# not considered cells
pot.add_pair('line_tension', nlist, params={'lambda': 0.5})
pot.add_pair('boundary_bending', nlist, kappa=0.3)

# Soft repulsion stabilises the simulation in a number of ways.
#
# This potential serves an important purpose during division by affecting a
# soft constraint on the shape of the triangulation.  For an obtuse triangle in
# the triangulation, as its obtuse angle tends to \pi so the radius of the
# circumcircle and the corresponding dual vertex go to infinity. This is not by
# itself a problem however as the obtuse angle becomes large, small movements
# in the associated triangle vertex cause wild changes in the position of the
# dual vertex. we cannot handle this behaviour without drastically reducing the
# timestep. Soft repulsion solves this problem by maintaining some separation
# between the vertices of the triangle.
#
# Again the forces due to this potential are phased in over 100 timesteps.
pot.add_pair('soft', nlist, k=10.0, a=1.0, phase_in='linear', min_val=0.0, max_val=0.5)

# frequent logging of simple metrics
logs = []
logs.append(samos.Logger(sys, 'cell.log', potential=pot, freq=100, size=True, area=True, avg_perim=True, vp_energy=True))

# .vtp file for the cell centres, boundary particles and delaunay triangulation.
dumps = []
dumps.append(samos.Dump(sys, 'cell', nlist, type='vtp', start=0, freq=1000, include_mesh=True, multi=True))
# .vtp file for the polygonal cell shapes
dumps.append(samos.Dump(sys, 'cell_dual', nlist, type='vtp', start=0, freq=1000, multi=True, dual=True))
# Data dump. Has extension '.dat' .
dumps.append(samos.Dump(sys, 'cell', nlist, type='full', start=0, freq=1000, multi=True, id=True, tp=True, boundary=True, coordinate=True, velocity=True, force=True, director=True, area=True, cell_area=True, cell_perim=True, keys=True))
# faces files can be used to reconstruct the triangulation and the mesh in python for analysis.
dumps.append(samos.Dump(sys, 'faces', nlist, type='face', start=0, freq=1000, multi=True))

# Population growth dynamics
# If death_rate is non-zero then cells may die with probability based on their
# age.  The freq parameter controls the frequency with which Samos checks
# whether cell divisions should occur.  In this case cells will have the
# opportunity to divide every 25 steps. Lower numbers give smoother rate of
# division but that comes at the cost of extra computation.  Cells have their
# preferred area increased at a rate set by 'growth_rate'.  Cells can divide if
# their area is greater than max_area and do so with a probability that
# increases linearly with area and with the factor 'division_rate'.
populations = samos.PopulationManager(sys, nlist=nlist)
populations.add('cell', group='internal', division_rate=0.01, freq=25, max_area=2.8, growth_rate=0.002, death_rate=0.0)

# Running the simulation
#
# Often helpful to have a lower timestep for simulations with division. Here it is 0.005.

# Flexible boundary
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.005)
integrators.add('brownian_pos', group='all', seed=1, mu=1.0)

sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist, populations=populations)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(100000)
# sim.run(1000000)

