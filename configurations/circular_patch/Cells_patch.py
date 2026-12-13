#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_circular_patch_Cells_patch.conf."""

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
# *  (at your option) any later version.
# *
# *  SAMoS is distributed in the hope that it will be useful,
# *  but WITHOUT ANY WARRANTY; without even the implied warranty of
# *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# *  GNU General Public License for more details.
# *
# *  You should have received a copy of the GNU General Public License
# *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
# *
# * ****************************************************************************

#
# Simulation of N=3183 active particles interacting with the
# soft-core potential confined on the surface of the xy plane
# We also allow for population control using random population.
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (1000x1000x10, not periodic),
# particles
# (converted from the legacy input file patch.dat).
sys = samos.System('patch.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
# Use keyword "triangulation" to use Delaunay triangulation
nlist = samos.NeighbourList(sys, rcut=2.0, pad=0.5, build_faces=True, contact_distance=2.4, max_perimeter=30.0, triangulation=True)

# In following we define different data outputs

# Output particle velocities. Base name of the file is plane_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name plane_test_[time_step].vel (e.g., plane_test_0000010000.vel)
# and each file with contain a header with the description of its content
# dumps.append(samos.Dump(sys, 'plane_test', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
# dumps.append(samos.Dump(sys, 'plane_test', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# In order to generate a trajectory, we output coordinates every 1000 time steps
# In this case all snapshots will be stored in one file 'plane_test.dcd'
# dumps.append(samos.Dump(sys, 'plane_test', nlist, type='dcd', start=0, freq=1000))

# We also want to generate a director field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_dir.xyzv'
# dumps.append(samos.Dump(sys, 'plane_test_dir', nlist, type='xyzv', start=0, freq=1000, scale=0.25, header=True))

# In addition we want to generate a velocity field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_vel.xyzv'
# dumps.append(samos.Dump(sys, 'plane_test_vel', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True, header=True))

# Finally, every 10000 steps we generate a separate file that contains
# particle coordinates, velocities anf the director field (and the header)
# dumps.append(samos.Dump(sys, 'plane', nlist, type='mesh', start=0, freq=100, multi=True, header=True))

# We constrain all particles to move only on the xy plane with lx=100, ly = 100 (actually those are read from the box)
# Unlimited is important here, as it prevents cells from bouncing off of the boundary, and instead
# keep on moving in the plane
constraints = samos.Constrainer(sys)
constraints.add('plane', unlimited=True)

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
# pot.add_pair('soft', nlist, k=1.0)
# K is the area term stiffness, gamma is the perimeter stiffness
# lambda is the junction tension
pot = samos.Potential(sys)
pot.add_pair('vp', nlist, params={'K': 5.0, 'gamma': 0.0, 'lambda': 0.0, 'compute_stress': True})
# pot.add_pair('soft', nlist, k=5.0, use_particle_radii=True)
# line tension only applies to the particles that are on the boundary
# those particles do not have a polygon assigned to them and are, as such,
# not considered cells
# pot.add_pair('line_tension', nlist, params={'lambda': 0.005})

# logs.append(samos.Logger(sys, 'cell.log', potential=pot, freq=10, size=True, area=True, avg_perim=True, vp_energy=True, soft_energy=True, line_tension_energy=True))
logs = []
logs.append(samos.Logger(sys, 'cell.log', potential=pot, freq=10, size=True, area=True, avg_perim=True, vp_energy=True))

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically

# In order to relax the system and remove large overlaps
# we first run system using NVE integrator with maximum
# displacement limit=0.001. Time step is dt = 0.001
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('brownian', seed=1, nu=0.02, mu=1.0, v0=0.5)

sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for l in logs:
    sim.add_log(l)
sim.run(10000)

# positions and contacts of the direct space mesh
sim.add_dump(samos.Dump(sys, 'cell', nlist, type='vtp', start=0, freq=100, multi=True))
# dual mesh (i.e., cells) adding keyword dual_boundary would include boundary
# faces, although those will have no physical meaning (at the moment).
sim.add_dump(samos.Dump(sys, 'cell_dual', nlist, type='vtp', start=0, freq=100, multi=True, dual=True))
# standard data file.
# there are 3 flags for boundary particles, 0 - internal (inside), 1  - boundary, 2 - detached
sim.add_dump(samos.Dump(sys, 'cell', nlist, type='full', start=0, freq=100, multi=True, coordinate=True, velocity=True, a0=True, stress=True, cell_area=True, cell_perim=True, cont_num=True, boundary=True, header=True))

# freq sets how many steps between population control events
# max_area is the maximum area that a cell can have before it is guaranteed to divide
# 1+growth_rate is that scaling factor for targeted cell area
populations = samos.PopulationManager(sys, nlist=nlist)
sim.populations = populations
populations.add('cell', group='all', division_rate=0.0001, death_rate=0.0, freq=100, max_area=7.0, growth_rate=0.0001)

# Apply random population control only to group "g"
# Particle division rate is set to 1000
# Particle removal rate is set to 1000
# Division and removal are attempted only every 1000 steps
# populations.add('density', group='g', division_rate=0.1, death_rate=0.0, freq=100, change_prob_1=0.0, split_distance=2.0, change_prob_2=1.0, old_group='g', new_group='p', old_type=2, new_type=1)
# populations.add('density', group='all', division_rate=0.1, death_rate=0.001, freq=1000)
# populations.add('density', group='p', division_rate=0.0, death_rate=0.0001, freq=100, change_prob_1=0.0, change_prob_2=0.0)

# sys.set_ntypes(6)

# Finally, we run simulation for 100,000 time steps
sim.run(300000)

