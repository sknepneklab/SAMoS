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
 * \file pair_gay_berne_potential.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Gay-Berne potential between ellipsoids (pair_style gayberne of LAMMPS).
 */

#ifndef __PAIR_GAY_BERNE_POTENTIAL_HPP__
#define __PAIR_GAY_BERNE_POTENTIAL_HPP__

#include <cmath>
#include <vector>

#include "pair_potential.hpp"

using std::vector;

//! Parameters of the Gay-Berne potential for a pair of particle types
struct GayBerneParameters
{
  double eps;     //!< Energy scale (epsilon)
  double sigma;   //!< Length scale (sigma; distance at which the potential vanishes for spheres)
  double rcut;    //!< Cutoff distance (between particle centres)
};

/*! Gay-Berne potential between biaxial ellipsoids in the formulation of Berardi, Fava and Zannoni 
 *  and Everaers and Ejtehadi, as implemented in LAMMPS (pair_style gayberne):
 *
 *    U = U_r(h12) eta12 chi12,  U_r = 4 epsilon (rho^12 - rho^6),  rho = sigma/(h12 + gamma sigma),
 *
 *  with
 *   - h12 = r - sigma12, sigma12 = [r^T G12^{-1} r/(2 r^2)]^{-1/2}, G12 = R1 S1^2 R1^T + R2 S2^2 R2^T,
 *   - eta12 = [2 s1 s2/det G12]^{upsilon/2}, s_i = (a_i b_i + c_i^2) sqrt(a_i b_i),
 *   - chi12 = [2 r^T B12^{-1} r/r^2]^mu, B12 = R1 E1 R1^T + R2 E2 R2^T,
 *  where r is the separation of the centres, R_i the rotation from the body to the lab frame,
 *  S_i = diag(a_i, b_i, c_i) the semi-axes of particle i (its radius for particles that are not 
 *  ellipsoids) and E_i = diag(epsilon_a^{-1/mu}, epsilon_b^{-1/mu}, epsilon_c^{-1/mu}) the relative 
 *  well depths of the type of particle i for contacts along its body axes x, y and z (in LAMMPS
 *  terms side-to-side, face-to-face and end-to-end for an ellipsoid whose long axis is the body z
 *  axis). A smaller epsilon_k makes contacts along body axis k weaker.
 *
 *  If both particles are spheres (equal semi-axes and equal relative well depths), the interaction 
 *  is the Lennard-Jones potential 4 epsilon [(sigma/r)^12 - (sigma/r)^6] (shifted to zero at the 
 *  cutoff if requested). As in LAMMPS, interactions involving ellipsoids are not shifted.
 *
 *  The potential gives forces and torques (particle torques tau, used by brownian_sphere and 
 *  brownian_asphere integrators). 
 *
 *  Global parameters: epsilon (1), sigma (1), rcut (4 sigma), gamma (shift of the minimum, 1),
 *  upsilon (1), mu (2), epsilon_a, epsilon_b, epsilon_c (relative well depths of all types, 1) and 
 *  shifted. Parameters for pairs of types (set_pair_params): epsilon, sigma and rcut. Relative well
 *  depths for a type (set_pair_type_params): epsilon_a, epsilon_b, epsilon_c.
 */
class PairGayBernePotential : public PairPotential
{
public:
  
  PairGayBernePotential(SystemPtr sys, MessengerPtr msg, NeighbourListPtr nlist, ValuePtr val, pairs_type& param) : PairPotential(sys, msg, nlist, val, param)
  {
    if (!m_nlist)
    {
      m_msg->msg(Messenger::ERROR,"Gay-Berne pair potential requires neighbour list. None given.");
      throw runtime_error("Neighbour list required by Gay-Berne potential, but non specified.");
    }
    for (const char* key : {"epsilon", "sigma", "rcut", "gamma", "upsilon", "mu", "epsilon_a", "epsilon_b", "epsilon_c", "shifted"})
      m_known_params.push_back(key);
    string param_test = this->params_ok(param);
    if (param_test != "")
    {
      m_msg->msg(Messenger::ERROR,"Parameter \""+param_test+"\" is not a valid parameter for Gay-Berne pair potential.");
      throw runtime_error("Unknown parameter \""+param_test+"\" in Gay-Berne potential.");
    }
    m_eps = this->positive(param, "epsilon", 1.0);
    m_sigma = this->positive(param, "sigma", 1.0);
    m_rcut = this->positive(param, "rcut", 4.0*m_sigma);
    m_gamma = this->positive(param, "gamma", 1.0);
    m_upsilon = this->positive(param, "upsilon", 1.0);
    m_mu = this->positive(param, "mu", 2.0);
    double eps_abc[3] = {this->positive(param, "epsilon_a", 1.0), this->positive(param, "epsilon_b", 1.0), this->positive(param, "epsilon_c", 1.0)};
    if (param.find("shifted") != param.end())
    {
      m_msg->msg(Messenger::INFO,"Gay-Berne potential. Lennard-Jones interaction of spheres is shifted to zero at the cutoff (interactions of ellipsoids are not).");
      m_shifted = true;
      m_msg->write_config("potential.pair.gay_berne.shifted","true");
    }
    if (m_rcut > m_nlist->get_cutoff())
      m_msg->msg(Messenger::WARNING,"Neighbour list cutoff distance (" + lexical_cast<string>(m_nlist->get_cutoff())+
                 ") is smaller than the Gay-Berne cutoff distance ("+lexical_cast<string>(m_rcut)+"). Results will not be reliable.");
    m_pair_params.assign(m_ntypes, vector<GayBerneParameters>(m_ntypes, GayBerneParameters{m_eps, m_sigma, m_rcut}));
    m_well_depths.assign(m_ntypes, vector<double>(eps_abc, eps_abc + 3));
  }
  
  void set_pair_parameters(pairs_type& pair_param)
  {
    for (const char* key : {"type_1", "type_2"})
      if (pair_param.find(key) == pair_param.end())
      {
        m_msg->msg(Messenger::ERROR,string(key)+" has not been defined for pair potential parameters in Gay-Berne potential.");
        throw runtime_error("Missing key for pair potential parameters.");
      }
    for (pairs_type::iterator it = pair_param.begin(); it != pair_param.end(); it++)
      if (it->first != "type_1" && it->first != "type_2" && it->first != "epsilon" && it->first != "sigma" && it->first != "rcut")
        throw runtime_error("Unknown parameter \""+it->first+"\" for a pair of types in Gay-Berne potential (relative well depths are set with set_pair_type_params).");
    int t1 = this->type_index(pair_param["type_1"]), t2 = this->type_index(pair_param["type_2"]);
    GayBerneParameters& p = m_pair_params[t1][t2];
    string prefix = "potential.pair.gay_berne.type_"+pair_param["type_1"]+"_and_type_"+pair_param["type_2"]+".";
    if (pair_param.find("epsilon") != pair_param.end()) p.eps = this->positive(pair_param, "epsilon", m_eps, prefix);
    if (pair_param.find("sigma") != pair_param.end()) p.sigma = this->positive(pair_param, "sigma", m_sigma, prefix);
    if (pair_param.find("rcut") != pair_param.end()) p.rcut = this->positive(pair_param, "rcut", m_rcut, prefix);
    m_pair_params[t2][t1] = p;
    if (p.rcut > m_nlist->get_cutoff())
      m_msg->msg(Messenger::WARNING,"Neighbour list cutoff distance (" + lexical_cast<string>(m_nlist->get_cutoff())+
                 ") is smaller than the Gay-Berne cutoff distance ("+lexical_cast<string>(p.rcut)+") for particle types "+
                 pair_param["type_1"]+" and "+pair_param["type_2"]+". Results will not be reliable.");
    m_has_pair_params = true;
  }
  
  //! Relative well depths (epsilon_a, epsilon_b, epsilon_c) of a particle type
  void set_type_parameters(pairs_type& type_param)
  {
    if (type_param.find("type") == type_param.end())
    {
      m_msg->msg(Messenger::ERROR,"type has not been defined for the relative well depths in Gay-Berne potential.");
      throw runtime_error("Missing key for Gay-Berne type parameters.");
    }
    for (pairs_type::iterator it = type_param.begin(); it != type_param.end(); it++)
      if (it->first != "type" && it->first != "epsilon_a" && it->first != "epsilon_b" && it->first != "epsilon_c")
        throw runtime_error("Unknown parameter \""+it->first+"\" for a particle type in Gay-Berne potential.");
    int t = this->type_index(type_param["type"]);
    string prefix = "potential.pair.gay_berne.type_"+type_param["type"]+".";
    const char* keys[3] = {"epsilon_a", "epsilon_b", "epsilon_c"};
    for (int k = 0; k < 3; k++)
      if (type_param.find(keys[k]) != type_param.end())
        m_well_depths[t][k] = this->positive(type_param, keys[k], 1.0, prefix);
  }
  
  bool need_nlist() { return true; }
  
  void compute(double);
  
private:
  
  double m_eps;        //!< Energy scale
  double m_sigma;      //!< Length scale
  double m_rcut;       //!< Cutoff distance
  double m_gamma;      //!< Shift of the minimum
  double m_upsilon;    //!< Exponent of the orientation dependent energy function eta
  double m_mu;         //!< Exponent of the orientation dependent energy function chi
  vector<vector<GayBerneParameters> > m_pair_params;   //!< Parameters for pairs of types
  vector<vector<double> > m_well_depths;               //!< Relative well depths of each type
  
  //! Read a positive parameter
  double positive(pairs_type& param, const string& key, double def, const string& prefix = "potential.pair.gay_berne.")
  {
    double val = def;
    if (param.find(key) != param.end())
    {
      val = lexical_cast<double>(param[key]);
      if (!(val > 0.0) || std::isinf(val))
        throw runtime_error("Gay-Berne potential: "+key+" has to be a positive number.");
      m_msg->msg(Messenger::INFO,"Gay-Berne potential. "+key+" set to "+param[key]+".");
    }
    m_msg->write_config(prefix+key,lexical_cast<string>(val));
    return val;
  }
  
  //! Index of a particle type (types start at 1)
  int type_index(const string& type)
  {
    int t = lexical_cast<int>(type);
    if (t < 1 || t > m_ntypes)
      throw runtime_error("Gay-Berne potential: particle type "+type+" does not exist (there are "+lexical_cast<string>(m_ntypes)+" types).");
    return t - 1;
  }
  
};

typedef shared_ptr<PairGayBernePotential> PairGayBernePotentialPtr;

#endif
