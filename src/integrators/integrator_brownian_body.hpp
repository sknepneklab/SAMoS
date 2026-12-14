/* ***************************************************************************
 *
 *  Copyright (C) 2013-2026 University of Dundee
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
 * \file integrator_brownian_body.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Common part of the overdamped (Brownian) integrators of particles with orientation
 *        (brownian_sphere and brownian_asphere), modelled after fix brownian of LAMMPS.
 */

#ifndef __INTEGRATOR_BROWNIAN_BODY_H__
#define __INTEGRATOR_BROWNIAN_BODY_H__

#include <cmath>
#include <limits>

#include "integrator.hpp"
#include "rng.hpp"

using std::make_shared;

/*! Base class for Brownian integrators that propagate both the position and the orientation
 *  of particles (first-order Euler-Maruyama scheme).
 *
 *  Parameters shared by all of them:
 *   - seed: seed of the random number generator (default 0)
 *   - temperature: temperature (k_B T) of the bath; if not given, the temperature is controlled
 *     by the usual temperature_control mechanism (value min_val for a constant temperature)
 *   - rotation_temp: temperature of the rotational noise (default: same as temperature)
 *   - rng: distribution of the noise, uniform (default, as in LAMMPS), gaussian or none
 *     (both random distributions have zero mean and unit variance)
 *   - rotation_style: geometric (default; the orientation is rotated exactly by the rotation
 *     vector of the time step) or projection (first order update followed by normalisation)
 *   - planar_rotation: allow rotations only about the z axis of the box
 *
 *  Torques are taken from the particle torques (tau_x, tau_y, tau_z) and the random part of the
 *  dynamics is added directly to the equations of motion (forces and torques are not modified).
 *  The particle velocity is set to the displacement over the time step divided by the time step.
 */
class IntegratorBrownianBody : public Integrator
{
public:

  enum class Noise { Uniform, Gaussian, None };

  IntegratorBrownianBody(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist, ConstrainerPtr cons, ValuePtr temp, pairs_type& param, const string& name)
    : Integrator(sys, msg, pot, align, nlist, cons, temp, param), m_name(name)
  {
    for (const char* key : {"seed", "temperature", "rotation_temp", "rng", "rotation_style", "planar_rotation"})
      m_known_params.push_back(key);
    string prefix = "integrator." + m_name + ".";
    int seed = 0;
    if (param.find("seed") == param.end())
      m_msg->msg(Messenger::WARNING, m_name + " integrator. No random number generator seed specified. Using default 0.");
    else
      seed = lexical_cast<int>(param["seed"]);
    m_rng = make_shared<RNG>(seed);
    m_msg->write_config(prefix + "seed", lexical_cast<string>(seed));

    m_constant_temp = (param.find("temperature") != param.end());
    if (m_constant_temp)
    {
      m_temperature = lexical_cast<double>(param["temperature"]);
      if (m_temperature < 0.0)
        throw runtime_error(m_name + " integrator: temperature cannot be negative.");
      m_msg->msg(Messenger::INFO, m_name + " integrator. Temperature set to " + param["temperature"] + ".");
      m_msg->write_config(prefix + "temperature", lexical_cast<string>(m_temperature));
    }
    m_rotation_temp = -1.0;
    if (param.find("rotation_temp") != param.end())
    {
      m_rotation_temp = lexical_cast<double>(param["rotation_temp"]);
      if (m_rotation_temp < 0.0)
        throw runtime_error(m_name + " integrator: rotation_temp cannot be negative.");
      m_msg->msg(Messenger::INFO, m_name + " integrator. Temperature of rotational noise set to " + param["rotation_temp"] + ".");
      m_msg->write_config(prefix + "rotation_temp", lexical_cast<string>(m_rotation_temp));
    }

    m_noise = Noise::Uniform;
    if (param.find("rng") != param.end())
    {
      if (param["rng"] == "uniform") m_noise = Noise::Uniform;
      else if (param["rng"] == "gaussian") m_noise = Noise::Gaussian;
      else if (param["rng"] == "none") m_noise = Noise::None;
      else
      {
        m_msg->msg(Messenger::ERROR, m_name + " integrator. Unknown random number distribution (rng) " + param["rng"] + ". Use uniform, gaussian or none.");
        throw runtime_error("Unknown rng \"" + param["rng"] + "\" in " + m_name + " integrator.");
      }
    }
    m_msg->write_config(prefix + "rng", m_noise == Noise::Uniform ? "uniform" : (m_noise == Noise::Gaussian ? "gaussian" : "none"));

    m_geometric = true;
    if (param.find("rotation_style") != param.end())
    {
      if (param["rotation_style"] == "geometric") m_geometric = true;
      else if (param["rotation_style"] == "projection") m_geometric = false;
      else
      {
        m_msg->msg(Messenger::ERROR, m_name + " integrator. Unknown rotation_style " + param["rotation_style"] + ". Use geometric or projection.");
        throw runtime_error("Unknown rotation_style \"" + param["rotation_style"] + "\" in " + m_name + " integrator.");
      }
    }
    m_msg->write_config(prefix + "rotation_style", m_geometric ? "geometric" : "projection");

    m_planar = (param.find("planar_rotation") != param.end());
    if (m_planar)
    {
      m_msg->msg(Messenger::INFO, m_name + " integrator. Particles rotate only about the z axis of the box.");
      m_msg->write_config(prefix + "planar_rotation", "true");
    }
  }

protected:

  RNGPtr m_rng;             //!< Random number generator
  string m_name;            //!< Name of the integrator (for messages)
  bool m_constant_temp;     //!< If true, temperature is set with parameter temperature
  double m_temperature;     //!< Temperature (if constant)
  double m_rotation_temp;   //!< Temperature of the rotational noise (negative: same as temperature)
  Noise m_noise;            //!< Distribution of the noise
  bool m_geometric;         //!< Exact rotation (geometric) or first order update (projection)
  bool m_planar;            //!< Rotations only about the z axis of the box

  //! Current temperature
  double temperature()
  {
    return m_constant_temp ? m_temperature : m_temp->get_val(m_system->get_run_step());
  }

  //! Temperature of the rotational noise
  double rotation_temperature(double T) { return m_rotation_temp >= 0.0 ? m_rotation_temp : T; }

  //! Random number with zero mean and unit variance (or zero if noise is turned off)
  double noise()
  {
    switch (m_noise)
    {
      case Noise::Gaussian: return m_rng->gauss_rng(1.0);
      case Noise::Uniform:  return std::sqrt(12.0)*(m_rng->drnd() - 0.5);
      default: return 0.0;
    }
  }

  /*! Amplitude of the random displacement sqrt(2 k_B T dt / gamma) for friction gamma.
   *  An infinite friction coefficient blocks that degree of freedom.
   */
  double noise_amplitude(double T, double gamma)
  {
    if (std::isinf(gamma) || T <= 0.0) return 0.0;
    return std::sqrt(2.0*T*m_dt/gamma);
  }

  //! 1/gamma (zero for an infinite friction coefficient)
  static double inverse(double gamma) { return std::isinf(gamma) ? 0.0 : 1.0/gamma; }

  /*! Rotate particle p by the lab-frame rotation vector phi (angle |phi| about phi/|phi|).
   *  Both the director and the orientation (quaternion) are rotated. In the projection style
   *  the director is updated as n + phi x n (and normalised) and the orientation follows it.
   */
  void rotate(Particle& p, double phi_x, double phi_y, double phi_z)
  {
    if (m_planar) { phi_x = 0.0;  phi_y = 0.0; }
    if (m_geometric)
      p.rotate(samos::Quaternion::from_rotation_vector(phi_x, phi_y, phi_z));
    else
    {
      double n[3] = {p.nx, p.ny, p.nz};
      double m[3] = {n[0] + phi_y*n[2] - phi_z*n[1], n[1] + phi_z*n[0] - phi_x*n[2], n[2] + phi_x*n[1] - phi_y*n[0]};
      double len = std::sqrt(m[0]*m[0] + m[1]*m[1] + m[2]*m[2]);
      for (int k = 0; k < 3; k++) m[k] /= len;
      p.q = (samos::Quaternion::rotation_between(n, m)*p.q).normalised();
      p.nx = m[0];  p.ny = m[1];  p.nz = m[2];
    }
  }

  /*! Enforce constraints. If the constraint changes the director (e.g., projects it onto the
   *  tangent plane of a curved surface), the orientation is rotated by the same rotation.
   */
  void enforce_constraint(Particle& p)
  {
    double n_old[3] = {p.nx, p.ny, p.nz};
    m_constrainer->enforce(p);
    double n_new[3] = {p.nx, p.ny, p.nz};
    double d = (n_new[0]-n_old[0])*(n_new[0]-n_old[0]) + (n_new[1]-n_old[1])*(n_new[1]-n_old[1]) + (n_new[2]-n_old[2])*(n_new[2]-n_old[2]);
    if (d > 1e-24)
      p.q = (samos::Quaternion::rotation_between(n_old, n_new)*p.q).normalised();
  }

};

#endif
