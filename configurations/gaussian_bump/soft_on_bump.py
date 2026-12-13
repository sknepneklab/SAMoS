#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_gaussian_bump_soft_on_bump.conf."""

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
# Simulation of N=786 active particles interacting with the
# soft-core potential confined on the surface of a Gaussian bump
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (50x50x50, periodic),
# particles
# (converted from the legacy input file bump.dat).
sys = samos.System('bump.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.5, pad=0.5)

# In following we define different data outputs

# Output particle velocities. Base name of the file is bump_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name bump_test_[time_step].vel (e.g., bump_test_0000010000.vel)
# and each file with contain a header with the description of its content
dumps = []
dumps.append(samos.Dump(sys, 'bump_test', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
dumps.append(samos.Dump(sys, 'bump_test', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# We also want to generate a director field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'bump_test_dir.xyzv'
dumps.append(samos.Dump(sys, 'bump_test_dir', nlist, type='xyzv', start=0, freq=1000, scale=0.25, header=True))

# In addition we want to generate a velocity field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'bump_test_vel.xyzv'
dumps.append(samos.Dump(sys, 'bump_test_vel', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True, header=True))

# Finally, every 10000 steps we generate a separate file that contains
# particle coordinates, velocities anf the director field (and the header)
dumps.append(samos.Dump(sys, 'bump_test', nlist, type='full', start=0, freq=1000, multi=True, coordinate=True, velocity=True, director=True, header=True))

# We also produce VTP files for simple visualisation with Paraview
dumps.append(samos.Dump(sys, 'bump_test', nlist, type='vtp', start=0, freq=1000, multi=True))

# We constrain all particles to move only on the xy bump with lx=100, ly = 100 (actually those are read from the box)
constraints = samos.Constrainer(sys)
constraints.add('gaussian_bump', A=3.0, a=8.0, b=8.0)

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=0.0)

# Alignment will be done using polar aligner
# Coupling constant J = 0.25 (energy units)
aligner = samos.Aligner(sys)
aligner.add_pair('polar', nlist, J=1.0)

# we now add self-propulsion in the direction of the director
# alpha = 1.0 is the strength of propulsion
pot.add_external('self_propulsion', alpha=1.0)

# Set time step is dt = 0.01

# In order to relax the system and remove large overlaps
# we first run system using NVE integrator with maximum
# displacement limit=0.001. Time step is dt = 0.001
integrators = samos.IntegratorManager(sys, constraints, potential=pot, aligner=aligner, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('nve', limit=0.0001)

# Run for 10,000 steps
sim = samos.Simulation(sys, integrators, constraints, potential=pot, aligner=aligner, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
sim.run(10000)

integrators.remove('nve')

# Now we are at the point to execute actual simulations.
# We switch to the Brownian integrator for particle position
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# mu is particle mobility
integrators.add('brownian_pos', seed=0, mu=1.0)

# in order to integrate equations of motion for the director, we'll also use Brownian
# dynamics integrator. We'll set seed for the random number generator to 0 and
# add a bit of rotational noise (nu = 0.01)
integrators.add('brownian_align', seed=0, nu=0.01)

# Finally, we run simulation for 100,000 time steps
sim.run(1000000)

