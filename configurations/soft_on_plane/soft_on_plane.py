#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_soft_on_plane_soft_on_plane.conf."""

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
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (100x100x10, periodic),
# particles
# (converted from the legacy input file plane.dat).
sys = samos.System('plane.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.5, pad=0.5)

# sys.add_group('g1', type=1)
# sys.add_group('g2', type=2)

# In following we define different data outputs

# Output particle velocities. Base name of the file is plane_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name plane_test_[time_step].vel (e.g., plane_test_0000010000.vel)
# and each file with contain a header with the description of its content
dumps = []
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# In order to generate a trajectory, we output coordinates every 1000 time steps
# In this case all snapshots will be stored in one file 'plane_test.dcd'
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='dcd', start=0, freq=1000))

# We also want to generate a director field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_dir.xyzv'
dumps.append(samos.Dump(sys, 'plane_test_dir', nlist, type='xyzv', start=0, freq=1000, scale=0.25, header=True))

# In addition we want to generate a velocity field file that can be directly visualized by SimRePlay
# In this case all snapshots will be stored in one file 'plane_test_vel.xyzv'
dumps.append(samos.Dump(sys, 'plane_test_vel', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True, header=True))

# Finally, every 10000 steps we generate a separate file that contains
# particle coordinates, velocities anf the director field (and the header)
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='full', start=0, freq=1000, multi=True, coordinate=True, velocity=True, director=True, header=True))
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='vtp', start=0, freq=1000))

# We constrain all particles to move only on the xy plane with lx=100, ly = 100 (actually those are read from the box)
constraints = samos.Constrainer(sys)
constraints.add('plane')

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=1.0)
# pot.add_pair('gaussian', nlist, A=3.0, B=-1.0, alpha=3.0, beta=3.0, rA=0.0, rB=1.0)
# pot.add_pair('morse', nlist, D=1.0, a=4.0, use_particle_radii=True)

# Alignment will be done using polar aligner
# Coupling constant J = 1.0 (energy units)
aligner = samos.Aligner(sys)
aligner.add_pair('polar', nlist, J=1.0)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically
# logs.append(samos.Logger(sys, 'plane_test.log', potential=pot, aligner=aligner, freq=1000, velocity=True, soft_energy=True, polar_align=True))
# logs.append(samos.Logger(sys, 'plane_test.log', potential=pot, aligner=aligner, freq=1000, velocity=True, morse_energy=True))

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

# Lines below should be uncommented for simulating a multicomponent system

# pot.set_pair_params('gaussian', type_1=1, type_2=1, A=3.0, B=0.0, alpha=3.0, beta=3.0, rA=0.0, rB=1.0)
# pot.set_pair_params('gaussian', type_1=1, type_2=2, A=3.0, B=-1.0, alpha=3.0, beta=3.0, rA=0.0, rB=1.0)
# pot.set_pair_params('gaussian', type_1=2, type_2=2, A=3.0, B=0.0, alpha=3.0, beta=3.0, rA=0.0, rB=1.0)

# aligner.set_pair_params('polar', type_1=1, type_2=1, J=1.0)
# aligner.set_pair_params('polar', type_1=1, type_2=2, J=10.0)
# aligner.set_pair_params('polar', type_1=2, type_2=2, J=1.0)

pot.add_external('self_propulsion', alpha=1.0)

# NOTE: This example uses obsolete syntax that includes activity into integrator.
# Now we are at the point to execute actual simulations.
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
integrators.set_dt(0.01)
integrators.add('brownian_pos', seed=1, mu=1.0, group='all')
integrators.add('brownian_align', seed=1, mur=1.0, nu=0.1, group='all')
# integrators.add('brownian', seed=2, nu=0.01, mu=1.0, v0=2.5, group='g2')

# Finally, we run simulation for 100,000 time steps
sim.run(50000)

