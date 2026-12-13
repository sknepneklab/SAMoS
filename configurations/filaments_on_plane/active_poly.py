#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_filaments_on_plane_active_poly.conf."""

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
# Simulation of active polymer on a plane

# Messages produced by the simulation are sent to messages.msg file
msg = samos.Messenger('messages.msg')

# Read the initial configuration from a single JSON file: the box (61x61x2, periodic),
# particles, bonds and angles
# (converted from the legacy input files filaments.input, filaments.bonds and filaments.angles).
sys = samos.System('filaments.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=3.0, pad=0.5)

# In following we define different data outputs
# Ouput configuration in MOL2 format
dumps = []
dumps.append(samos.Dump(sys, 'poly_test', nlist, type='vtp', start=0, freq=100, multi=True))

# We constrain all particles to move only on the xy plane
constraints = samos.Constrainer(sys)
constraints.add('plane')

# polymers tend to align their tangent vectors
aligner = samos.Aligner(sys)
aligner.add_external('tangent', tau=0.1)

# All particles are interacting with the Lennard-Jones potential potential of strength 1
pot = samos.Potential(sys)
pot.add_pair('lj', nlist, epsilon=1.0, sigma=1.0, rcut=2.5, shifted=True)

# Activity is modelled using "motors", i.e., filaments puch against each other if their
# tangnet vectors point in oposite direction
pot.add_pair('motor', nlist, alpha=2.0, beta=2.0, a=1.5)

# add harmonic bonds
pot.add_bond('harmonic', k=330.0, l_eq=1.0)

# add harmonic angle potential
pot.add_angle('harmonic', k=10.0)

# We use NVE integrator to cure unphysical overlaps
integrators = samos.IntegratorManager(sys, constraints, potential=pot, aligner=aligner, nlist=nlist)
integrators.set_dt(0.005)
integrators.add('nve', limit=0.0001)

# Run for 10,000 steps
sim = samos.Simulation(sys, integrators, constraints, potential=pot, aligner=aligner, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
sim.run(1000)

integrators.remove('nve')

# Now we are at the point to execute actual simulations
# We switch the integrator to brownian.
# Integrate equations of motion using Brownian dynamics.
# seed is the initial seed for the random number generator
# dt is the integrator time step (in Lennard-Jones units)
# nu sets the width of the distribution for random changes of velocity
# mu is particle mobility
# v0 is the intensity of the self-propelling velocity
# we use contstant temperature, with the value set by paramter min_val
integrators.set_dt(0.00025)
integrators.add('brownian', seed=1, nu=0.0, mu=1.0, v0=0.0, temperature_control='constant', min_val=0.5, group='all')
# integrators.add('brownian', seed=1, nu=0.0, mu=1.0, v0=0.0, group='all')

# Finally, we run simulation for 1,000,000 time steps
sim.run(100000)
