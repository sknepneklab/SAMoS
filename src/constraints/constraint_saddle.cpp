/* ***************************************************************************
 *
 *  Copyright (C) 2013-2016 University of Dundee
 *  All rights reserved. 
 *
 *  This file is part of SAMoS (Soft Active Matter on Surfaces) program.
 *
 *  SAMoS is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  SAMoS is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * ****************************************************************************/

/*!
 * \file constraint_saddle.cpp
 * \date 25-Dec-2026
 * \brief Implementation of the saddle constraint
 */ 

#include "constraint_saddle.hpp"

/*! Put the particle onto the saddle and project its velocity and director onto the tangent plane.
 *  Particles beyond the rim are put back on it. If their velocity points outwards, the component 
 *  perpendicular to the rim is reversed.
 *  \param p Reference to the particle object
*/
void ConstraintSaddle::enforce(Particle& p)
{
  if (m_group != "all" && find(p.groups.begin(),p.groups.end(),m_group) == p.groups.end())
    return;
  double rho_sq = p.x*p.x + p.y*p.y;
  // Particles that were put back lie on the rim up to a rounding error, which must not decide if they are reflected again.
  bool outside = rho_sq > (1.0 + 1e-12)*m_rim*m_rim;
  if (outside)
  {
    double scale = m_rim/sqrt(rho_sq);
    p.x *= scale;  p.y *= scale;
    p.z = (p.x*p.x - p.y*p.y)/(2.0*m_R);
  }
  Constraint::enforce(p);
  if (outside)
  {
    // Direction along the rim, then the direction in the tangent plane that points out of the surface
    double tx = -p.y, ty = p.x, tz = -2.0*p.x*p.y/m_R;
    double mx = ty*p.Nz - tz*p.Ny, my = tz*p.Nx - tx*p.Nz, mz = tx*p.Ny - ty*p.Nx;
    double len = sqrt(mx*mx + my*my + mz*mz);
    if (mx*p.x + my*p.y < 0.0) len = -len;
    mx /= len;  my /= len;  mz /= len;
    double v_out = p.vx*mx + p.vy*my + p.vz*mz;
    if (v_out > 0.0)
    {
      p.vx -= 2.0*v_out*mx;  p.vy -= 2.0*v_out*my;  p.vz -= 2.0*v_out*mz;
    }
  }
}

/*! Compute normal to the surface at p
 *  
 *  Normal vector is computed as the normalized gradient vector at point p. It has a positive z component.
 *  \param p Reference to the particle object
 *  \param Nx x coordinate of the normal
 *  \param Ny y coordinate of the normal
 *  \param Nz z coordinate of the normal
*/
void ConstraintSaddle::compute_normal(Particle& p, double& Nx, double& Ny, double& Nz)
{
  this->compute_gradient(p,Nx,Ny,Nz);
  double len_N = -sqrt(Nx*Nx + Ny*Ny + Nz*Nz);
  Nx /= len_N; Ny /= len_N; Nz /= len_N;
  p.Nx = Nx; p.Ny = Ny; p.Nz = Nz;
}

/*! Compute gradient at a point 
 *  \param p reference to a point
*/
void ConstraintSaddle::compute_gradient(Particle&p, double& gx, double& gy, double& gz)
{
  gx =  p.x/m_R;
  gy = -p.y/m_R; 
  gz = -1.0;
}

/*! Compute constraint value at particle p
 *  \param p reference to the particle
*/
double ConstraintSaddle::constraint_value(Particle& p)
{
  return (p.x*p.x - p.y*p.y)/(2.0*m_R) - p.z;
}
