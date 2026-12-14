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
 * \file integrator_brownian_pos.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 29-Dec-2015
 * \brief Declaration of IntegratorBrownianPos class
 */ 

#ifndef __INTEGRATOR_BROWNIAN_POS_H__
#define __INTEGRATOR_BROWNIAN_POS_H__

#include <cmath>

#include "integrator.hpp"
#include "rng.hpp"

using std::sqrt;

/*! IntegratorBrownian class implements Brownian dynamics for the particle position.
    Particle director will not be integrated. 
*/
class IntegratorBrownianPos : public Integrator
{
public:
  
  //! Constructor
  //! \param sys Pointer to a System object containing all particles
  //! \param msg Internal message handler
  //! \param pot Pairwise and external interaction handler
  //! \param align Pairwise and external alignment handler
  //! \param nlist Neighbour list object
  //! \param cons Enforces constraints to the manifold surface
  //! \param temp Temperature control object
  //! \param param Contains information about all parameters 
  IntegratorBrownianPos(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist,  ConstrainerPtr cons, ValuePtr temp, pairs_type& param) : Integrator(sys, msg, pot, align, nlist, cons, temp, param)
  { 
    m_known_params.push_back("mu");
    m_known_params.push_back("gamma_t");
    m_known_params.push_back("seed");
    m_known_params.push_back("temperature");
    m_known_params.push_back("rng");
    string param_test = this->params_ok(param);
    if (param_test != "")
    {
      m_msg->msg(Messenger::ERROR,"Parameter \""+param_test+"\" is not a valid parameter for brownian_pos integrator.");
      throw runtime_error("Unknown parameter \""+param_test+"\" in brownian_pos integrator.");
    }
    if (param.find("mu") != param.end() && param.find("gamma_t") != param.end())
    {
      m_msg->msg(Messenger::ERROR,"Brownian dynamics integrator for particle position. Give either mobility (mu) or friction (gamma_t), not both.");
      throw runtime_error("Both mu and gamma_t given in brownian_pos integrator.");
    }
    if (param.find("gamma_t") != param.end())
    {
      double gamma_t = lexical_cast<double>(param["gamma_t"]);
      if (!(gamma_t > 0.0))
        throw runtime_error("brownian_pos integrator: gamma_t has to be positive.");
      m_msg->msg(Messenger::INFO,"Brownian dynamics integrator for particle position. Setting friction to "+param["gamma_t"]+" (mobility 1/gamma_t).");
      m_mu = 1.0/gamma_t;
    }
    else if (param.find("mu") == param.end())
    {
      m_msg->msg(Messenger::WARNING,"Brownian dynamics integrator for particle position. Mobility not set. Using default value 1.");
      m_mu = 1.0;
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Brownian dynamics integrator for particle position. Setting mobility to "+param["mu"]+".");
      m_mu = lexical_cast<double>(param["mu"]);
    }
    m_msg->write_config("integrator.brownian_pos.mu",lexical_cast<string>(m_mu));
    m_constant_temp = (param.find("temperature") != param.end());
    if (m_constant_temp)
    {
      m_temperature = lexical_cast<double>(param["temperature"]);
      if (m_temperature < 0.0)
        throw runtime_error("brownian_pos integrator: temperature cannot be negative.");
      m_msg->msg(Messenger::INFO,"Brownian dynamics integrator for particle position. Temperature set to "+param["temperature"]+".");
      m_msg->write_config("integrator.brownian_pos.temperature",param["temperature"]);
    }
    // Distribution of the noise (gaussian by default; uniform as in fix brownian of LAMMPS; none)
    m_rng_type = "gaussian";
    if (param.find("rng") != param.end())
    {
      m_rng_type = param["rng"];
      if (m_rng_type != "gaussian" && m_rng_type != "uniform" && m_rng_type != "none")
      {
        m_msg->msg(Messenger::ERROR,"Brownian dynamics integrator for particle position. Unknown rng "+m_rng_type+". Use gaussian, uniform or none.");
        throw runtime_error("Unknown rng \""+m_rng_type+"\" in brownian_pos integrator.");
      }
    }
    m_msg->write_config("integrator.brownian_pos.rng",m_rng_type);
    if (param.find("seed") == param.end())
    {
      m_msg->msg(Messenger::WARNING,"Brownian dynamics integrator for particle position. No random number generator seed specified. Using default 0.");
      m_rng = make_shared<RNG>(0);
      m_msg->write_config("integrator.brownian_pos.seed",lexical_cast<string>(0));
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Brownian dynamics integrator for particle position. Setting random number generator seed to "+param["seed"]+".");
      m_rng = make_shared<RNG>(lexical_cast<int>(param["seed"]));
      m_msg->write_config("integrator.brownian_pos.seed",param["seed"]);
    }
  }
  
  
  //! Propagate system for a time step
  void integrate();
  
private:
  
  RNGPtr  m_rng;          //!< Random number generator 
  double  m_mu;           //!< Mobility 
  bool m_constant_temp = false;   //!< Temperature given with parameter temperature
  double m_temperature = 0.0;     //!< Temperature (if constant)
  string m_rng_type;              //!< Distribution of the noise (gaussian, uniform or none)
  
  //! Random number with zero mean and unit variance
  double noise()
  {
    if (m_rng_type == "uniform") return sqrt(12.0)*(m_rng->drnd() - 0.5);
    if (m_rng_type == "none") return 0.0;
    return m_rng->gauss_rng(1.0);
  }
  
};

typedef shared_ptr<IntegratorBrownianPos> IntegratorBrownianPosPtr;

#endif
