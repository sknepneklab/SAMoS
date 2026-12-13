#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_lj_langevin_langevin_lj.conf."""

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
# *   (c) 2015, 2016
# *
# *   Author: Silke Henkes
# *
# *   Department of Physics
# *   Institute for Complex Systems and Mathematical Biology
# *   University of Aberdeen
# *
# *   (c) 2014, 2015, 2016
# *
# *   This program cannot be used, copied, or modified without
# *   explicit written permission of the authors.
# *
# * ***************************************************************

#
# Simulation of N=300 passive monodisperse spherical particlesinteracting with the
# Lennard-Jones potential confined on the surface of the xy plane
#

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (100x100x10, periodic),
# particles
# (converted from the legacy input file particles.dat).
sys = samos.System('particles.json', messenger=msg)

# We set the neighbour list with cutoff distance 3.0 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=3.0, pad=0.5)

# In following we define different data outputs

# Output particle positions and velocities. Base name of the file is langevin_plane
# File extension will we '.dat'. Output will be generated every 1000 time steps
# staring from the step 0. Each snapshots will be stored in a separate file (keyword 'multi')
# with name langevin_plane_[time_step].vel (e.g., langevin_plane_0000010000.dat)
# and each file with contain a header with the description of its content
# we use keyword "unwrap" to print "unwrapped" positions of particles thus allowing
# simple calculation of quantites such as the mean square displacement
dumps = []
dumps.append(samos.Dump(sys, 'langevin_plane', nlist, type='full', start=0, freq=1000, multi=True, coordinate=True, velocity=True, unwrap=True, header=True))

# we also dump resutls in VTP format for easy visualisation with Paraview
dumps.append(samos.Dump(sys, 'langevin_plane', nlist, type='vtp', start=0, freq=1000, multi=True))

# We constrain all particles to move only on the xy plane
constraints = samos.Constrainer(sys)
constraints.add('plane')

# All particles are interacting with the Lennard-Jones potential of strength
# epsilon = 1.0 (energy units)
# range sigma = 1.0 (length units)
# cutoff distance rcut = 2.5 (length units)
# and it is shited to zero at the cutoff
pot = samos.Potential(sys)
pot.add_pair('lj', nlist, epsilon=1.0, sigma=1.0, rcut=2.5, shifted=True)

# We would also like to monitor measure a few quantities
# Here we define a log that keeps track of step, velocity, and Lennard-Jones energy
# These quantities will be logged once every 100 steps
# Note that step is always logged automatically
logs = []
logs.append(samos.Logger(sys, 'langevin_plane.log', potential=pot, freq=1000, velocity=True, lj_energy=True))

# We use the Langevin integrator.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# gamma sets the friction
# We use runs simulations at a constant temperature set my min_val paramter (in this case, it is set to 2.4)
# Integrator is applied to all particles (group "all")
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('langevin', seed=1, gamma=1.0, min_val=2.4, temperature_control='constant', group='all')
# integrators.add('brownian', seed=2, nu=0.01, mu=1.0, v0=2.5, group='g2')

# Finally, we run simulation for 100,000 time steps
sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
for l in logs:
    sim.add_log(l)
sim.run(1000000)

