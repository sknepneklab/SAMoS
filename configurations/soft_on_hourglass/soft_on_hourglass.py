#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_soft_on_hourglass_soft_on_hourglass.conf."""

import samos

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

# WARNING! Configuration files are case senisitve!

#
# Simulation of N=600 active particles interacting with the
# soft-core potential confined on the surface of a hourglass
#
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (30x30x30, periodic),
# particles
# (converted from the legacy input file hourglass.dat).
sys = samos.System('hourglass.json', messenger=msg)

# We set the neighbour list with cutoff distance 1.5 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)

# In following we define different data outputs

# Output particle velocities. Base name of the file is hourglass_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name hourglass_test_[time_step].vel (e.g., hourglass_test_0000010000.vel)
# and each file with contain a header with the description of its content
dumps = []
dumps.append(samos.Dump(sys, 'hourglass_test', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
dumps.append(samos.Dump(sys, 'hourglass_test', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# In order to generate a trajectory, we output coordinates every 1000 time steps
# In this case all snapshots will be stored in one file 'hourglass_test.dcd'
dumps.append(samos.Dump(sys, 'hourglass_test', nlist, type='dcd', start=0, freq=1000))

# It is also useful to have director field printed out (SimRePlay format)
dumps.append(samos.Dump(sys, 'hourglass_test_dir', nlist, type='xyzv', start=0, scale=0.2, freq=1000, header=True))

# As is the velocity field (also SimRePlay format)
dumps.append(samos.Dump(sys, 'hourglass_test_vel', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True, header=True))

# Finally, every 10000 steps we generate a separate file that contains
# particle coordinates, velocities and directors
dumps.append(samos.Dump(sys, 'hourglass_test', nlist, type='full', start=0, freq=10000, multi=True, coordinate=True, velocity=True, director=True, header=True))

# We constrain all particles to move only on the surface of a hourglass if radius R = 10 with amplitude A = 2.0
# It is assumed that we have only one waist (node)
constraints = samos.Constrainer(sys)
constraints.add('hourglass', R=10.0, A=2.0)

# All particles are interacting with the soft-core potential of strength
# k = 10.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=10.0)

# Alignment will be done using polar aligner
# Coupling constant J = 1.0 (energy units)
aligner = samos.Aligner(sys)
aligner.add_pair('polar', nlist, J=1.0)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically
logs = []
logs.append(samos.Logger(sys, 'hourglass_test.log', potential=pot, aligner=aligner, freq=1000, velocity=True, soft_energy=True, polar_align=True, vec_velocity=True))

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
for l in logs:
    sim.add_log(l)
sim.run(10000)

integrators.remove('nve')

# Now we are at the point to execute actual simulations.
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
integrators.add('brownian', seed=0, nu=0.002, mu=1.0, v0=1.0)

# Finally, we run simulation for 100,000 time steps
sim.run(100000)

