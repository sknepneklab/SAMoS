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
 * \file external_self_propulsion.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 29-Dec-2015
 * \brief Implementation of the self propulsion for active particles.
 */ 

#include "external_self_propulsion.hpp"

/*! Apply self propulsion to all particles */
void ExternalSelfPropulsion::compute()
{
  int N = m_system->size();
  double alpha = m_alpha;
  
  // Nematic activity: random reversals, at most once per time step (forces may be computed more than once per step)
  if (m_nematic && m_system->get_step() != m_last_step)
  {
    m_last_step = m_system->get_step();
    double prob = m_system->get_integrator_step()/m_tau;
    for (int i = 0; i < N; i++)
    {
      Particle& p = m_system->get_particle(i);
      if (!(m_exclude_boundary && p.boundary) && m_rng->drnd() < prob)
        this->reverse(p);
    }
  }
  
  for (int i = 0; i < N; i++)
  {
    Particle& p = m_system->get_particle(i);
    if (!(m_exclude_boundary && p.boundary))
    {
      if (m_has_params)
        alpha = m_type_params[p.get_type()-1]["alpha"];
      if (m_axis < 0)
      {
        p.fx += alpha*p.nx;
        p.fy += alpha*p.ny;
        p.fz += alpha*p.nz;
      }
      else
      {
        double e[3];
        p.q.axis(m_axis, e);
        p.fx += alpha*e[0];
        p.fy += alpha*e[1];
        p.fz += alpha*e[2];
      }
    }
  }
}

void ExternalSelfPropulsion::reverse(Particle& p)
{
  double u[3];   // axis of the rotation by pi (lab frame)
  int body_axis = m_axis;
  if (body_axis < 0)
  {
    // A director along a body axis (as kept by brownian_sphere and brownian_asphere integrators)
    // is reversed like that body axis, which leaves the shape of the particle unchanged
    double n[3] = {p.nx, p.ny, p.nz}, e[3];
    for (int k = 0; k < 3 && body_axis < 0; k++)
    {
      p.q.axis(k, e);
      if (fabs(n[0]*e[0] + n[1]*e[1] + n[2]*e[2]) > 1.0 - 1e-10)
        body_axis = k;
    }
  }
  if (body_axis >= 0)
    p.q.axis(body_axis == 2 ? 0 : 2, u);
  else
  {
    double n[3] = {p.nx, p.ny, p.nz}, N[3] = {p.Nx, p.Ny, p.Nz};
    double N_len = sqrt(N[0]*N[0] + N[1]*N[1] + N[2]*N[2]);
    double n_dot_N = n[0]*N[0] + n[1]*N[1] + n[2]*N[2];
    if (N_len > 0.0 && fabs(n_dot_N) < 1e-6*N_len)
      for (int k = 0; k < 3; k++) u[k] = N[k]/N_len;
    else
    {
      double m[3] = {-n[0], -n[1], -n[2]};
      samos::Quaternion r = samos::Quaternion::rotation_between(n, m);
      double len = sqrt(r.x*r.x + r.y*r.y + r.z*r.z);
      u[0] = r.x/len;  u[1] = r.y/len;  u[2] = r.z/len;
    }
  }
  p.rotate(samos::Quaternion(0.0, u[0], u[1], u[2]));
}
