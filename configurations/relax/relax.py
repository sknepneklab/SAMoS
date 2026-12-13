#!/usr/bin/env python
"""Converted from the legacy SAMoS configuration file configurations_relax_relax.conf."""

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
# *
# *  (at your option) any later version.
# *  SAMoS is distributed in the hope that it will be useful,
# *  but WITHOUT ANY WARRANTY; without even the implied warranty of
# *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# *  GNU General Public License for more details.
# *
# *  You should have received a copy of the GNU General Public License
# *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
# *
# * ****************************************************************************/

# This is just a particle simulation with soft repulsion and no active forces.
# The purpose is to assist in building input configurations.
# A configuration like this can be used to relax the system of particles with randomly
# generated positions.

# All runtime messages will be sent to file messages.msg
msg = samos.Messenger('messages.msg')

# Parameter files are written in JSON format for data curation
msg.add_config_file('configuration', 'json')

# Read the initial configuration from a single JSON file: the box (100x100x10, not periodic),
# particles
# (converted from the legacy input file out.input).
sys = samos.System('out.json', messenger=msg)

# We set the neighbour list with cutoff distance 2.4 and padding distance of 0.5
nlist = samos.NeighbourList(sys, rcut=2.5, pad=0.5)

# We constrain all particles to move only on the xy plane.
constraints = samos.Constrainer(sys)
constraints.add('plane', unlimited=True)

# set radius 'a' large enough that the particles will seperate
pot = samos.Potential(sys)
pot.add_pair('soft', nlist, k=10.0, a=2.0)

# Can output the vtp file to see exactly what is happening during relaxation.
dumps = []
dumps.append(samos.Dump(sys, 'particles', nlist, type='vtp', start=0, freq=1000, include_mesh=True, multi=True))
# We are going to convert the .dat dump to a new imput file
dumps.append(samos.Dump(sys, 'relax', nlist, type='full', start=0, freq=1000, multi=True, id=True, tp=True, coordinate=True, velocity=True, director=True, normal=True, boundary=True, keys=True))

# relax the system without moving the boundary
# Typically the nve integrator is used for relaxing the system.
# If the brownian integrator is insufficient use that instead (See soft_on_plane example)
integrators = samos.IntegratorManager(sys, constraints, potential=pot, nlist=nlist)
integrators.set_dt(0.001)
integrators.add('brownian', group='internal', seed=1, nu=0.1, mu=1.0, v0=0.0)
# Fro more stable results use the nve integrator
# integrators.add('nve', group='internal', seed=1)

sim = samos.Simulation(sys, integrators, constraints, potential=pot, nlist=nlist)
for d in dumps:
    sim.add_dump(d)
sim.run(1000)

