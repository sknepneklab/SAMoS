#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_Cornea_flat_plane_circle_homeo_three_groups.conf."""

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
# Simulation of N=variable active particles interacting with the
# soft-core potential confined inside a circle of glued particles

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (500x500x10, periodic),
# particles
# (converted from the legacy input file plane_circle_cornea.txt).
sys = samos.System('plane_circle_cornea.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
# Longer for gaussian: reaches out till 3
nlist = samos.NeighbourList(sys, rcut=3.2, pad=0.5)

# The particles are divided into three groups: group 1 is moving, group 2 are the glued stem cells and group 3 is the glued boundary
sys.add_group('g1', type=1)
sys.add_group('g2', type=2)
sys.add_group('g3', type=3)

# In following we define different data outputs

# Output particle velocities. Base name of the file is plane_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name plane_test_[time_step].vel (e.g., plane_test_0000010000.vel)
# and each file with contain a header with the description of its content
# dumps.append(samos.Dump(sys, 'circle_test', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
# dumps.append(samos.Dump(sys, 'circle_test', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# In order to generate a trajectory, we output coordinates every 1000 time steps
# In this case all snapshots will be stored in one file 'plane_test.dcd'
# dumps.append(samos.Dump(sys, 'circle_test', nlist, type='dcd', start=0, freq=1000))

# We also want to generate a director field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_dir.xyzv'
# dumps.append(samos.Dump(sys, 'circle_test_dir', nlist, type='xyzv', start=0, freq=1000, scale=0.25, header=True))

# In addition we want to generate a velocity field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_vel.xyzv'
# dumps.append(samos.Dump(sys, 'circle_test_vel', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True, header=True))

# Finally, every 10000 steps we generate a separate file that contains
# particle coordinates, velocities anf the director field (and the header)
dumps = []
dumps.append(samos.Dump(sys, 'plane_circle_test', nlist, type='full', start=0, freq=2000, multi=True, id=True, flag=True, tp=True, radius=True, coordinate=True, velocity=True, director=True, header=True))

# We constrain all particles to move only on the xy plane with lx=100, ly = 100 (actually those are read from the box)
constraints = samos.Constrainer(sys)
constraints.add('plane', lx=500, ly=500)

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=1.0)
# pot.add_pair('gaussian', nlist, A=2.0, B=-1.0)
# pot.add_pair('morse', nlist, D=1.5, a=1.0, re=1)

# Alignment will be done using polar aligner
# Coupling constant J = 1.0 (energy units)
aligner = samos.Aligner(sys)
aligner.add_pair('polar', nlist, J=1.0)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically
logs = []
logs.append(samos.Logger(sys, 'plane_test.log', potential=pot, aligner=aligner, freq=1000, velocity=True, soft_energy=True, polar_align=True))

# NVE integrator appears buggy if not soft
# In order to relax the system and remove large overlaps
# we first run system using NVE integrator with maximum
# displacement limit=0.001. Time step is dt = 0.001
integrators = samos.IntegratorManager(sys, constraints, potential=pot, aligner=aligner, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('nve', limit=0.0001, group='g1')

# Run for 10,000 steps
sim = samos.Simulation(sys, integrators, constraints, potential=pot, aligner=aligner, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(10000)

# Disable the first integrator
integrators.remove('nve', 'g1')

# Define the circle interaction parameters: Gaussian interaction between group 1 particles, strong repulsion
# between group 1 and 2 particles
# pot.set_pair_params('gaussian', type_1=1, type_2=1, A=2.0, B=-1.0)
# pot.set_pair_params('gaussian', type_1=1, type_2=2, A=10.0, B=-1.0)
# pot.set_pair_params('gaussian', type_1=2, type_2=2, A=2.0, B=-1.0)
# pot.set_pair_params('morse', type_1=1, type_2=1, D=1.5, a=1.0, re=1)
# pot.set_pair_params('morse', type_1=1, type_2=2, D=3.0, a=1.0, re=1)
# pot.set_pair_params('morse', type_1=2, type_2=2, D=1.5, a=1.0, re=1)
pot.set_pair_params('soft', type_1=1, type_2=1, k=1.0)
pot.set_pair_params('soft', type_1=1, type_2=2, k=10.0)
pot.set_pair_params('soft', type_1=1, type_2=3, k=10.0)
pot.set_pair_params('soft', type_1=2, type_2=2, k=1.0)
pot.set_pair_params('soft', type_1=2, type_2=3, k=1.0)
pot.set_pair_params('soft', type_1=3, type_2=3, k=1.0)

# Same for polar; have them interact, here to explore different boundary conditions
aligner.set_pair_params('polar', type_1=1, type_2=1, J=0.25)
aligner.set_pair_params('polar', type_1=1, type_2=2, J=0.25)
aligner.set_pair_params('polar', type_1=2, type_2=2, J=0.0)
aligner.set_pair_params('polar', type_1=1, type_2=3, J=0.0)
aligner.set_pair_params('polar', type_1=2, type_2=3, J=0.0)
aligner.set_pair_params('polar', type_1=3, type_2=3, J=0.0)

# Now we are at the point to execute actual simulations.
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
integrators.add('brownian', seed=1, nu=0.002, mu=1.0, v0=0.05, group='g1')
# No integrator for the second one: they are glued

# Apply random population control only to group "g1 inside"
# Particle division rate is set to 1000
# Particle removal rate is set to 1000
# Division and removal are attempted only every 1000 steps
populations = samos.PopulationManager(sys, nlist=nlist)
sim.populations = populations
populations.add('density', group='g1', division_rate=0.0, death_rate=0.00025, freq=1000, change_prob_1=0.0, change_prob_2=0.0, old_group='g1', new_group='g1', old_type=1, new_type=1)
# populations.add('density', group='g2', division_rate=0.1, death_rate=0.0, freq=1000, change_prob_1=0.0, split_distance=0.05, change_prob_2=1.0, old_group='g2', new_group='g1', old_type=2, new_type=1)
populations.add('density', group='g2', division_rate=0.025, death_rate=0.0, freq=1000, split_distance=0.0, rho_max=1000.0, change_prob_2=1.0, old_group='g2', new_group='g1', old_type=2, new_type=1)

# Finally, we run simulation for 100,000 time steps
sim.run(1000000)

