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
 * \file integrator_brownian_asphere.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Brownian dynamics of rigid bodies with anisotropic friction, e.g. ellipsoids (fix brownian/asphere of LAMMPS).
 */

#ifndef __INTEGRATOR_BROWNIAN_ASPHERE_H__
#define __INTEGRATOR_BROWNIAN_ASPHERE_H__

#include "integrator_brownian_body.hpp"

/*! Overdamped dynamics of rigid bodies whose translational and rotational friction tensors are 
 *  diagonal in the body frame (after fix brownian/asphere of LAMMPS). With R the rotation from 
 *  the body to the lab frame (given by the orientation quaternion q of the particle), 
 *
 *    dr = R [ Gamma_t^{-1} R^T F dt + (2 k_B T dt Gamma_t^{-1})^{1/2} xi ],
 *    dphi_b = Gamma_r^{-1} R^T tau dt + (2 k_B T_rot dt Gamma_r^{-1})^{1/2} eta,
 *
 *  where Gamma_t = diag(gamma_t_eigen) and Gamma_r = diag(gamma_r_eigen) and xi, eta are random 
 *  vectors (zero mean, unit variance). The body is rotated by the body-frame rotation vector 
 *  dphi_b: exactly (rotation_style geometric, default) or, as in LAMMPS, with the first order 
 *  update q <- (q + q (0, dphi_b)/2)/|...| (rotation_style projection).
 *  An infinite friction coefficient (inf) freezes the corresponding degree of freedom. For 
 *  example, bodies moving in the xy plane with their body z axis along the box z axis use 
 *  gamma_t_eigen = [gt1, gt2, inf] and gamma_r_eigen = [inf, inf, gr3].
 *  
 *  The director n of the particle is the body-frame vector "dipole" (default [1, 0, 0], the 
 *  body x axis) rotated into the lab frame. It is updated every time step so that self 
 *  propulsion, aligners and output that use the director follow the orientation of the body.
 *
 *  Parameters: gamma_t_eigen and gamma_r_eigen (three values each, default [1, 1, 1]), dipole and
 *  the parameters common to all integrators of this family (see IntegratorBrownianBody).
 */
class IntegratorBrownianAsphere : public IntegratorBrownianBody
{
public:
  
  IntegratorBrownianAsphere(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist, ConstrainerPtr cons, ValuePtr temp, pairs_type& param) 
    : IntegratorBrownianBody(sys, msg, pot, align, nlist, cons, temp, param, "brownian_asphere")
  { 
    m_known_params.push_back("gamma_t_eigen");
    m_known_params.push_back("gamma_r_eigen");
    m_known_params.push_back("dipole");
    string param_test = this->params_ok(param);
    if (param_test != "")
    {
      m_msg->msg(Messenger::ERROR,"Parameter \""+param_test+"\" is not a valid parameter for brownian_asphere integrator.");
      throw runtime_error("Unknown parameter \""+param_test+"\" in brownian_asphere integrator.");
    }
    this->friction(param, "gamma_t_eigen", m_gamma_t);
    this->friction(param, "gamma_r_eigen", m_gamma_r);
    m_dipole[0] = 1.0;  m_dipole[1] = 0.0;  m_dipole[2] = 0.0;
    if (param.find("dipole") != param.end())
    {
      vector<double> d = parse_numbers(param["dipole"], 3, "dipole");
      double len = sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
      if (len == 0.0)
        throw runtime_error("brownian_asphere integrator: dipole cannot be a zero vector.");
      for (int k = 0; k < 3; k++) m_dipole[k] = d[k]/len;
    }
    m_msg->msg(Messenger::INFO,"brownian_asphere integrator. Director is along body-frame vector (" + lexical_cast<string>(m_dipole[0]) + ", " 
                               + lexical_cast<string>(m_dipole[1]) + ", " + lexical_cast<string>(m_dipole[2]) + ").");
    m_msg->write_config("integrator.brownian_asphere.dipole", lexical_cast<string>(m_dipole[0]) + " " + lexical_cast<string>(m_dipole[1]) + " " + lexical_cast<string>(m_dipole[2]));
  }
  
  //! Propagate system for a time step
  void integrate();
  
private:
  
  double m_gamma_t[3];   //!< Translational friction coefficients along body axes
  double m_gamma_r[3];   //!< Rotational friction coefficients about body axes
  double m_dipole[3];    //!< Director in the body frame
  
  void friction(pairs_type& param, const string& key, double gamma[3])
  {
    gamma[0] = gamma[1] = gamma[2] = 1.0;
    if (param.find(key) == param.end())
      m_msg->msg(Messenger::WARNING,"brownian_asphere integrator. " + key + " not set. Using default values [1, 1, 1].");
    else
    {
      vector<double> g = parse_numbers(param[key], 3, key);
      for (int k = 0; k < 3; k++)
      {
        if (!(g[k] > 0.0))
          throw runtime_error("brownian_asphere integrator: values of " + key + " have to be positive (or inf).");
        gamma[k] = g[k];
      }
    }
    string val = lexical_cast<string>(gamma[0]) + " " + lexical_cast<string>(gamma[1]) + " " + lexical_cast<string>(gamma[2]);
    m_msg->msg(Messenger::INFO,"brownian_asphere integrator. " + key + " = [" + val + "].");
    m_msg->write_config("integrator.brownian_asphere." + key, val);
  }
  
};

typedef shared_ptr<IntegratorBrownianAsphere> IntegratorBrownianAspherePtr;

#endif
