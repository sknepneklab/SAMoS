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
 * \file integrator_brownian_asphere.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Brownian dynamics of rigid bodies with anisotropic friction.
 */

#include "integrator_brownian_asphere.hpp"

void IntegratorBrownianAsphere::integrate()
{
  double T = this->temperature();
  double T_rot = this->rotation_temperature(T);
  double mu_t[3], mu_r[3], B_t[3], B_r[3];
  for (int k = 0; k < 3; k++)
  {
    mu_t[k] = inverse(m_gamma_t[k]);   mu_r[k] = inverse(m_gamma_r[k]);
    B_t[k] = this->noise_amplitude(T, m_gamma_t[k]);
    B_r[k] = this->noise_amplitude(T_rot, m_gamma_r[k]);
  }
  vector<int> particles = m_system->get_group(m_group_name)->get_particles();
  
  for (int pi : particles)
  {
    Particle& p = m_system->get_particle(pi);
    double R[3][3];
    p.q.rotation_matrix(R);
    // Force and torque in the body frame
    double f[3], t[3];
    for (int k = 0; k < 3; k++)
    {
      f[k] = R[0][k]*p.fx + R[1][k]*p.fy + R[2][k]*p.fz;
      t[k] = R[0][k]*p.tau_x + R[1][k]*p.tau_y + R[2][k]*p.tau_z;
    }
    // Displacement and rotation vector in the body frame (random numbers drawn in a fixed order)
    double d[3], phi[3];
    for (int k = 0; k < 3; k++)
      d[k] = mu_t[k]*f[k]*m_dt + B_t[k]*this->noise();
    for (int k = 0; k < 3; k++)
      phi[k] = mu_r[k]*t[k]*m_dt + B_r[k]*this->noise();
    // Translation (lab frame)
    double dx = R[0][0]*d[0] + R[0][1]*d[1] + R[0][2]*d[2];
    double dy = R[1][0]*d[0] + R[1][1]*d[1] + R[1][2]*d[2];
    double dz = R[2][0]*d[0] + R[2][1]*d[1] + R[2][2]*d[2];
    p.x += dx;  p.y += dy;  p.z += dz;
    p.vx = dx/m_dt;  p.vy = dy/m_dt;  p.vz = dz/m_dt;
    // Rotation 
    if (m_planar)
    {
      // keep only the rotation about the z axis of the box
      double phi_z = R[2][0]*phi[0] + R[2][1]*phi[1] + R[2][2]*phi[2];
      p.q = (samos::Quaternion::from_rotation_vector(0.0, 0.0, phi_z)*p.q).normalised();
    }
    else if (m_geometric)
      p.q = (p.q*samos::Quaternion::from_rotation_vector(phi[0], phi[1], phi[2])).normalised();
    else
    {
      samos::Quaternion dq = p.q*samos::Quaternion(0.0, phi[0], phi[1], phi[2]);
      p.q = samos::Quaternion(p.q.w + 0.5*dq.w, p.q.x + 0.5*dq.x, p.q.y + 0.5*dq.y, p.q.z + 0.5*dq.z).normalised();
    }
    p.director_from_orientation(m_dipole);
    this->enforce_constraint(p);
    p.age += m_dt;
  }
  m_system->update_mesh();
}
