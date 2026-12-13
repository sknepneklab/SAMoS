#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_two_component_plane_two_component_plane.conf."""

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
# Simulation of N=3183 particles of two types interacting with the
# soft-core potential confined on the surface of the xy plane. 50% of
# particles are acive moving with active velocity v0=0.5. Other 50% of
# the particles are passive, but subject to Brownian noise at T=0.3.
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (100x100x10, periodic),
# particles
# (converted from the legacy input file plane.dat).
sys = samos.System('plane.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.5, pad=0.5)

sys.add_group('passive', type=1)
sys.add_group('active', type=2)

# In following we define different data outputs

# Every 10000 steps we generate a separate file that contains
# particle radius, type, coordinates, velocities and the director field (and the header)
dumps = []
dumps.append(samos.Dump(sys, 'two_component', nlist, type='full', start=0, freq=1000, multi=True, radius=True, tp=True, coordinate=True, velocity=True, director=True, header=True))

# We constrain all particles to move only on the xy plane
constraints = samos.Constrainer(sys)
constraints.add('plane')

# All particles are interacting with the soft-core potential of strength
# k = 1.0 (energy units)
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=1.0)

# Alignment will be done using polar aligner
# Coupling constant J = 1.0 (energy units)
aligner = samos.Aligner(sys)
aligner.add_pair('polar', nlist, J=1.0)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, soft core potenetial energy, and alignment
# These quantities will be logged once every 1000 steps
# Note that step is always logged automatically
logs = []
logs.append(samos.Logger(sys, 'two_component.log', potential=pot, aligner=aligner, freq=1000, velocity=True, soft_energy=True, polar_align=True))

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

# we need to disable nve integrator
integrators.remove('nve')

# We want only active paritcles to align with each other, we we only set J=1 for 2-2 pairs
aligner.set_pair_params('polar', type_1=1, type_2=1, J=0.0)
aligner.set_pair_params('polar', type_1=1, type_2=2, J=0.0)
aligner.set_pair_params('polar', type_1=2, type_2=2, J=1.0)

# Now we are at the point to execute actual simulations.
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
# we first set integrator for active particles
integrators.add('brownian', group='active', seed=1, nu=0.001, mu=1.0, v0=0.5)

# and another one for passive particles, but this time at temperature T = 0.3
# temperature_control tells integrator to use constnat temeprature set by paramter
# min_val. in this case max_val and steps are ignored. if we choose temperature_control=linear
# then temeprature in linearly interpolated between min_val and max_val
integrators.add('brownian', group='passive', seed=4, nu=0.0, mu=1.0, v0=0.0, temperature_control='constant', min_val=0.3, max_val=0.3, steps=1000)

# Finally, we run simulation for 100,000 time steps
sim.run(100000)

