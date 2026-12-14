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
 * \file integrator_brownian_sphere.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Brownian dynamics of particles with isotropic friction and a director.
 */

#include "integrator_brownian_sphere.hpp"

void IntegratorBrownianSphere::integrate()
{
  double T = this->temperature();
  double T_rot = this->rotation_temperature(T);
  double B_t = this->noise_amplitude(T, m_gamma_t);
  double B_r = this->noise_amplitude(T_rot, m_gamma_r);
  double mu_t = 1.0/m_gamma_t, mu_r = 1.0/m_gamma_r;
  vector<int> particles = m_system->get_group(m_group_name)->get_particles();
  
  for (int pi : particles)
  {
    Particle& p = m_system->get_particle(pi);
    double dx = mu_t*p.fx*m_dt + B_t*this->noise();
    double dy = mu_t*p.fy*m_dt + B_t*this->noise();
    double dz = mu_t*p.fz*m_dt + B_t*this->noise();
    double phi_x = mu_r*p.tau_x*m_dt + B_r*this->noise();
    double phi_y = mu_r*p.tau_y*m_dt + B_r*this->noise();
    double phi_z = mu_r*p.tau_z*m_dt + B_r*this->noise();
    p.x += dx;  p.y += dy;  p.z += dz;
    p.vx = dx/m_dt;  p.vy = dy/m_dt;  p.vz = dz/m_dt;
    this->rotate(p, phi_x, phi_y, phi_z);
    this->enforce_constraint(p);
    p.age += m_dt;
  }
  m_system->update_mesh();
}
