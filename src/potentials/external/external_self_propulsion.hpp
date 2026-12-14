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
 * \file external_self_propulsion.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 29-Dec-2015
 * \brief Declaration of ExternalSelfPropulsion class
 */ 

#ifndef __EXTERNAL_SELF_PROPULSION_HPP__
#define __EXTERNAL_SELF_PROPULSION_HPP__

#include "external_potential.hpp"
#include "rng.hpp"

using std::make_shared;


/*! ExternalSelfPropulsion handles active motion
 *  where each particle receives a force equal to
 *  \f$ \vec F_i = \alpha \vec n_i \f$, where \f$ \alpha \f$ 
 *  is the activity and \f$ \vec n_i \f$ is the director (polarisation). 
 *
 *  With parameter axis (x, y or z), the force is along that axis of the body frame of the particle
 *  (given by its orientation quaternion, e.g. the long axis of an ellipsoid) instead of the director.
 *
 *  Activity is polar by default. With the flag nematic, the direction of the active force is reversed
 *  at random with rate 1/tau (probability dt/tau per time step; parameters tau and seed). The 
 *  reversal rotates the particle by pi about a perpendicular axis (body z for axes x and y, body x 
 *  for axis z; the same for a director along a body axis; otherwise the normal of the particle if 
 *  it is perpendicular to the director, or any axis perpendicular to the director). Such rotations leave ellipsoids (and their interactions) unchanged but reverse the 
 *  director, so the direction of the active force is always visible in the output.
 *  \note This is not a potential, but to avoid code bloating we place it
 *  in the same class structure as regular external potential.
*/
class ExternalSelfPropulsion : public ExternalPotential
{
public:
  
  //! Constructor
  //! \param sys Pointer to the System object
  //! \param msg Pointer to the internal state messenger
  //! \param param Contains information about all parameters (gravity strength)
  ExternalSelfPropulsion(SystemPtr sys, MessengerPtr msg, pairs_type& param) : ExternalPotential(sys, msg, param)  
  {
    for (pairs_type::iterator it = param.begin(); it != param.end(); it++)
      if (it->first != "alpha" && it->first != "axis" && it->first != "nematic" && it->first != "tau" && it->first != "seed" && it->first != "exclude_boundary")
      {
        m_msg->msg(Messenger::ERROR,"Parameter \""+it->first+"\" is not a valid parameter for self propulsion.");
        throw runtime_error("Unknown parameter \""+it->first+"\" in self propulsion.");
      }
    m_axis = -1;
    if (param.find("axis") != param.end())
    {
      string axis = param["axis"];
      if (axis == "x") m_axis = 0;
      else if (axis == "y") m_axis = 1;
      else if (axis == "z") m_axis = 2;
      else if (axis != "director")
      {
        m_msg->msg(Messenger::ERROR,"Self propulsion. Axis has to be x, y, z (body axes) or director. Got "+axis+".");
        throw runtime_error("Unknown axis \""+axis+"\" in self propulsion.");
      }
      m_msg->msg(Messenger::INFO,"Self propulsion along the "+axis+(m_axis >= 0 ? " body axis." : "."));
      m_msg->write_config("potential.external.self_propulsion.axis",axis);
    }
    m_nematic = (param.find("nematic") != param.end());
    m_last_step = -1;
    if (m_nematic)
    {
      if (param.find("tau") == param.end())
      {
        m_msg->msg(Messenger::ERROR,"Self propulsion. Nematic activity needs the mean time between reversals (tau).");
        throw runtime_error("Missing parameter tau for nematic self propulsion.");
      }
      m_tau = lexical_cast<double>(param["tau"]);
      if (!(m_tau > 0.0))
        throw runtime_error("Self propulsion: tau has to be positive.");
      int seed = (param.find("seed") != param.end()) ? lexical_cast<int>(param["seed"]) : 0;
      if (param.find("seed") == param.end())
        m_msg->msg(Messenger::WARNING,"Self propulsion. No random number generator seed specified for nematic reversals. Using default 0.");
      m_rng = make_shared<RNG>(seed);
      m_msg->msg(Messenger::INFO,"Nematic self propulsion. The active force is reversed with rate 1/tau, tau = "+param["tau"]+".");
      m_msg->write_config("potential.external.self_propulsion.nematic","true");
      m_msg->write_config("potential.external.self_propulsion.tau",lexical_cast<string>(m_tau));
      m_msg->write_config("potential.external.self_propulsion.seed",lexical_cast<string>(seed));
    }
    else if (param.find("tau") != param.end())
      throw runtime_error("Self propulsion: tau is used only with nematic activity.");
    if (param.find("alpha") == param.end())
    {
      m_msg->msg(Messenger::WARNING,"No activity specified for self propulsion. Setting it to 1.");
      m_alpha = 1.0;
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Activity in self propulsion set to "+param["alpha"]+".");
      m_alpha = lexical_cast<double>(param["alpha"]);
    }
    m_msg->write_config("potential.external.self_propulsion.alpha",lexical_cast<string>(m_alpha));
  }
                                                                                                                
  //! Get the total potential energy (this is not a potential so remove 0!)
  double get_potential_energy() { return 0.0; } //!< \return value of the total potential energy
  
  //! Set pair parameters data for pairwise interactions    
  void set_parameters(pairs_type& pair_param)
  {
    map<string,double> param;
    
    if (pair_param.find("type") == pair_param.end())
    {
      m_msg->msg(Messenger::ERROR,"type has not been defined for self propulsion.");
      throw runtime_error("Missing key for self propulsion.");
    }
    
    int type = lexical_cast<int>(pair_param["type"]);
        
    if (pair_param.find("alpha") != pair_param.end())
    {
      m_msg->msg(Messenger::INFO,"Self propulsion. Setting alpha to "+pair_param["alpha"]+" for particle pair of type "+lexical_cast<string>(type)+".");
      param["alpha"] = lexical_cast<double>(pair_param["alpha"]);
    }
    else
    {
      m_msg->msg(Messenger::INFO,"Self propulsion. Using default alpha ("+lexical_cast<string>(m_alpha)+") for particle pair of type "+lexical_cast<string>(type)+").");
      param["alpha"] = m_alpha;
    }
    m_msg->write_config("potential.external.self_propulsion.type_"+pair_param["type"]+".alpha",lexical_cast<string>(param["alpha"]));

    m_type_params[type-1]["alpha"] = param["alpha"];
    
    m_has_params = true;
  }
  
  //! Computes forces for all particles
  void compute();
  
  
private:
       
  double m_alpha;    //!< activity
  int m_axis;        //!< Body axis of the active force (0, 1, 2) or -1 for the director
  bool m_nematic;    //!< Nematic activity (random reversals of the direction)
  double m_tau;      //!< Mean time between reversals (nematic activity)
  RNGPtr m_rng;      //!< Random number generator for reversals
  int m_last_step;   //!< Last time step in which reversals were done (they are done once per time step)
  
  //! Reverse the direction of the active force of particle p
  void reverse(Particle& p);
  
};

typedef shared_ptr<ExternalSelfPropulsion> ExternalSelfPropulsionPtr;

#endif
