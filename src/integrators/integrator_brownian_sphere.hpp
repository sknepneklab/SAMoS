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
 * \file integrator_brownian_sphere.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Brownian dynamics of particles with isotropic friction and a director (fix brownian/sphere of LAMMPS).
 */

#ifndef __INTEGRATOR_BROWNIAN_SPHERE_H__
#define __INTEGRATOR_BROWNIAN_SPHERE_H__

#include "integrator_brownian_body.hpp"

/*! Overdamped dynamics of particles with isotropic translational and rotational friction
 *  (after fix brownian/sphere of LAMMPS):
 *
 *    dr = F/gamma_t dt + sqrt(2 k_B T dt/gamma_t) xi,
 *    dphi = tau/gamma_r dt + sqrt(2 k_B T_rot dt/gamma_r) eta,
 *
 *  where xi and eta are random vectors with independent components of zero mean and unit 
 *  variance, F the force, tau the torque and dphi the rotation vector of the time step. 
 *  The director n (the dipole in LAMMPS) and the orientation of the body frame are rotated by dphi.
 *  The translational diffusion coefficient is k_B T/gamma_t and the rotational one k_B T_rot/gamma_r.
 *
 *  Parameters: gamma_t (default 1), gamma_r (default 1) and the parameters common to all 
 *  integrators of this family (see IntegratorBrownianBody).
 */
class IntegratorBrownianSphere : public IntegratorBrownianBody
{
public:
  
  IntegratorBrownianSphere(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist, ConstrainerPtr cons, ValuePtr temp, pairs_type& param) 
    : IntegratorBrownianBody(sys, msg, pot, align, nlist, cons, temp, param, "brownian_sphere")
  { 
    m_known_params.push_back("gamma_t");
    m_known_params.push_back("gamma_r");
    string param_test = this->params_ok(param);
    if (param_test != "")
    {
      m_msg->msg(Messenger::ERROR,"Parameter \""+param_test+"\" is not a valid parameter for brownian_sphere integrator.");
      throw runtime_error("Unknown parameter \""+param_test+"\" in brownian_sphere integrator.");
    }
    m_gamma_t = this->friction(param, "gamma_t");
    m_gamma_r = this->friction(param, "gamma_r");
  }
  
  //! Propagate system for a time step
  void integrate();
  
private:
  
  double m_gamma_t;   //!< Translational friction coefficient
  double m_gamma_r;   //!< Rotational friction coefficient
  
  double friction(pairs_type& param, const string& key)
  {
    double gamma = 1.0;
    if (param.find(key) == param.end())
      m_msg->msg(Messenger::WARNING,"brownian_sphere integrator. " + key + " not set. Using default value 1.");
    else
      gamma = lexical_cast<double>(param[key]);
    if (!(gamma > 0.0))
      throw runtime_error("brownian_sphere integrator: " + key + " has to be positive.");
    m_msg->msg(Messenger::INFO,"brownian_sphere integrator. " + key + " = " + lexical_cast<string>(gamma) + ".");
    m_msg->write_config("integrator.brownian_sphere." + key, lexical_cast<string>(gamma));
    return gamma;
  }
  
};

typedef shared_ptr<IntegratorBrownianSphere> IntegratorBrownianSpherePtr;

#endif
