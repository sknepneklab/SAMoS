#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_population_on_plane_population_on_plane.conf."""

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

#
# Simulation of N=3183 active particles interacting with the
# soft-core potential confined on the surface of the xy plane
# We also allow for population control using random population.
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (100x100x10, periodic),
# particles
# (converted from the legacy input file plane.dat).
sys = samos.System('plane.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.5, pad=0.5)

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
dumps = []
dumps.append(samos.Dump(sys, 'plane_test', nlist, type='full', start=0, freq=10000, multi=True, id=True, flag=True, tp=True, radius=True, coordinate=True, velocity=True, director=True, header=True))

# We constrain all particles to move only on the xy plane with lx=100, ly = 100 (actually those are read from the box)
constraints = samos.Constrainer(sys)
constraints.add('plane', lx=100, ly=100)

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=1.0, ntypes=1)
# pot.add_pair('morse', nlist, D=1.5, a=1.0, re=1)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically
logs = []
logs.append(samos.Logger(sys, 'plane_test.log', potential=pot, freq=1000, velocity=True, soft_energy=True))

# In order to relax the system and remove large overlaps
# we first run system using NVE integrator with maximum
# displacement limit=0.001. Time step is dt = 0.001
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('nve', limit=0.0001)

# Run for 10,000 steps
sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(10000)

# Disable integrator nve
integrators.remove('nve')

# define group "g" with particles of type 2
sys.add_group('g', type=2)
sys.add_group('p', type=1)

# Now we are at the point to execute actual simulations.
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
integrators.add('brownian', seed=1, nu=0.8, mu=1.0, v0=0.5)

# Apply random population control only to group "g"
# Particle division rate is set to 1000
# Particle removal rate is set to 1000
# Division and removal are attempted only every 1000 steps
populations = samos.PopulationManager(sys, nlist=nlist)
sim.populations = populations
populations.add('density', group='g', division_rate=0.1, death_rate=0.0, freq=100, change_prob_1=0.0, split_distance=2.0, change_prob_2=1.0, old_group='g', new_group='p', old_type=2, new_type=1)
# populations.add('density', group='all', division_rate=0.1, death_rate=0.001, freq=1000)
populations.add('density', group='p', division_rate=0.0, death_rate=0.0001, freq=100, change_prob_1=0.0, change_prob_2=0.0)

sys.set_ntypes(6)

# Finally, we run simulation for 100,000 time steps
sim.run(1000000)

