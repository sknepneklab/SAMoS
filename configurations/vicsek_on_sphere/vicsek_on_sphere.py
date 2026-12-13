#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_vicsek_on_sphere_vicsek_on_sphere.conf."""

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
# Simulation of N=400 active particles interacting only via Vicsek
# type alignement interaction.
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (30x30x30, not periodic),
# particles
# (converted from the legacy input file sphere.dat).
sys = samos.System('sphere.json', messenger=msg)

# We set the neighbour list with cutoff distance 1.0 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=1.0, pad=0.5)

# In following we define different data outputs

# Output particle velocities. Base name of the file is sphere_test
# File extension will we '.vel'. Output will be generated every 10000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name sphere_test_[time_step].vel (e.g., sphere_test_0000010000.vel)
# and each file with contain a header with the description of its content
dumps = []
dumps.append(samos.Dump(sys, 'vicsek_sphere', nlist, type='velocity', start=0, freq=10000, multi=True, header=True))

# Same as above, but the format will be XYZ and file extension '.xyz'
dumps.append(samos.Dump(sys, 'vicsek_sphere', nlist, type='xyz', start=0, freq=10000, multi=True, header=True))

# In order to generate a trajectory, we output coordinates every 1000 time steps
# In this case all snapshots will be stored in one file 'sphere_test.dcd'
dumps.append(samos.Dump(sys, 'vicsek_sphere', nlist, type='dcd', start=0, freq=1000))

# Finally, every 10000 steps we generate a separate file that contains only
# particle coordinates (and the header)
dumps.append(samos.Dump(sys, 'vicsek_sphere', nlist, type='full', start=0, freq=10000, multi=True, coordinate=True, velocity=True, director=True, header=True))

# Produce output for direct visualization with SimRePlay
dumps.append(samos.Dump(sys, 'vicsek_sphere', nlist, type='xyzv', start=0, freq=1000, scale=0.1, velocity=True))

# We constrain all particles to move only on the surface of a sphere if radius r = 10
constraints = samos.Constrainer(sys)
constraints.add('sphere', r=10.0)

# All particles are interacting via Viscke type alignment.
# allign all particles within radius rcut
aligner = samos.Aligner(sys)
aligner.add_pair('vicsek', nlist, rcut=1.0)

# Integrate equations of motion using Viscek dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units) - not used here but HAS TO be included due to limitations in the code
# mu is particle mobility
# eta controls the width of the random noise potential
integrators = samos.IntegratorManager(sys, constraints, aligner=aligner, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('vicsek', seed=1, mu=1.0, eta=0.1, v0=1)

# Finally, we run simulation for 100,000 time steps
sim = samos.Simulation(sys, integrators, constraints, aligner=aligner, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
sim.run(100000)

