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

# Utility code for generating intial configuration for cell simulations.
# This code places N cells in a patch of radius R keeing in mind that the 
# minimum distance between two cells shold be greater than a certain value.

import os
import sys
import argparse
import numpy as np
from random import uniform
from datetime import *
import math as m
# CellList2D lives in ../lj_langevin
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lj_langevin'))
from CellList2D import *



parser = argparse.ArgumentParser()
parser.add_argument("-o", "--output", type=str, default='patch.json', help="output file name (JSON configuration if it ends in .json, otherwise the legacy text format)")
parser.add_argument("-R", "--radius", type=float, default=20.0, help="patch radius")
parser.add_argument("-N", "--num", type=int, default=100, help="number of particles")
parser.add_argument("-m", "--min_dist", type=float, default=1.5, help="minium distance between particles")
parser.add_argument("-A", "--A0", type=float, default=m.pi, help="native cell area")
args = parser.parse_args()

print()
print("\tSoft Actve Matter on Surfaces (SAMoS)")
print("\tGenerates a circial cell patch")
print()
print("\tRastko Sknepnek")
print("\tUniversity of Dundee")
print("\t(c) 2015")
print("\t----------------------------------------------")
print()
print("\tOutput files : ", args.output)
print("\tPatch radius : ", args.radius)
print("\tNumber of cells : ", args.num)
print("\tMinimum distance between cells : ", args.min_dist)
print()

start = datetime.now()

R = args.radius
cl = CellList2D([2.2*R,2.2*R],2*args.min_dist)

particles = []
i = 0
while i < args.num:
  x, y = uniform(-R,R), uniform(-R,R)
  if (x**2 + y**2 < R**2):
    cid = cl.get_cell_idx((x,y))
    can_add = True
    for nb in cl.cell_list[cid].neighbors:
      for idx in cl.cell_list[nb].indices:
        xi, yi = particles[idx]
        dx, dy = x-xi, y-yi
        if dx*dx + dy*dy < args.min_dist**2: 
          can_add = False
          break
      if not can_add: 
        break
    if can_add:
      print("Successfully added particle : ", i)
      particles.append((x,y))
      cl.add_particle((x,y),i)
      i += 1

directors = []
for i in range(len(particles)):
  phi = uniform(0,2*m.pi)
  directors.append((m.cos(phi),m.sin(phi)))

if args.output.endswith('.json'):
  # Single JSON configuration. The patch is free (not periodic) and grows during the simulation,
  # so the box is large: 1000 x 1000 x 10 (as used by Cells_patch_v2.py), or larger if the patch does not fit.
  # Particles get a director, the normal to the plane (needed for the tesselation) and the native area A0.
  import samos
  Lxy = max(1000.0, 2.2*R)
  conf = samos.Configuration(box=(Lxy, Lxy, 10.0), periodic=False,
                             metadata={"generator": "make_circular_patch.py", "parameters": vars(args)})
  conf.add_particles(np.array(particles), n=np.array(directors), normal=(0.0, 0.0, 1.0), A0=args.A0)
  conf.drop_defaults()
  conf.write(args.output)
else:
  out = open(args.output,'w')
  # Careful! New output format / input format for code with keys
  # Note: everything not specified is set to default values
  # in this case nz=0 and z =0 
  # Need to give initial values for the normal to the surface, nvx, nvy and nvy because constraint comes in later
  # needs to be there to do tesselation and compute proper surfaces
  # Last is native area ("polydispersity" can be introduced this way)
  out.write('keys:  id  x y nx ny nvx nvy nvz area\n')
  for i in range(len(particles)):
    x,y = particles[i]
    nx,ny = directors[i]
    out.write('%4d  %f  %f  %f  %f  %f  %f  %f  %f\n' % (i,x,y, nx,ny, 0, 0, 1.0, args.A0))
  out.close()


end = datetime.now()

total = end - start

print()
print("  *** Completed in ", total.total_seconds(), " seconds *** ")
print()
