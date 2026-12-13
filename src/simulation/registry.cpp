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
 * \file registry.cpp
 * \brief Implementation of the global class factory registry.
 */

#include "registry.hpp"
#include "register.hpp"

#include <stdexcept>

using std::string;

namespace
{
  template <typename Map>
  typename Map::mapped_type& lookup(Map& m, const string& type, const string& category, MessengerPtr msg)
  {
    auto it = m.find(type);
    if (it == m.end())
    {
      string known;
      for (const auto& kv : m) known += (known.empty() ? "" : ", ") + kv.first;
      string text = "Unknown " + category + " \"" + type + "\". Available: " + known + ".";
      if (msg) msg->msg(Messenger::ERROR, text);
      throw std::invalid_argument(text);
    }
    return it->second;
  }

  template <typename Map>
  std::vector<string> keys(const Map& m)
  {
    std::vector<string> k;
    for (const auto& kv : m) k.push_back(kv.first);
    return k;
  }
}

Registry& registry()
{
  static Registry r;
  return r;
}

Registry::Registry()
{
  register_constraints(m_constraints);
  register_pair_potentials(m_pair_potentials);
  register_external_potentials(m_external_potentials);
  register_integrators(m_integrators);
  register_pair_aligners(m_pair_aligners);
  register_external_aligners(m_external_aligners);
  register_populations(m_populations);
  register_bond_potentials(m_bond_potentials);
  register_angle_potentials(m_angle_potentials);
  register_values(m_values);
}

ValuePtr Registry::make_value(const string& key, MessengerPtr msg, pairs_type& params)
{
  string type = "constant";
  if (params.find(key) != params.end()) type = params[key];
  return lookup(m_values, type, key, msg)(msg, params);
}

ConstraintPtr Registry::make_constraint(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_constraints, type, "constraint", msg)(sys, msg, params);
}

PairPotentialPtr Registry::make_pair_potential(const string& type, SystemPtr sys, NeighbourListPtr nlist, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  auto& f = lookup(m_pair_potentials, type, "pair potential", msg);
  return f(sys, msg, nlist, make_value("phase_in", msg, params), params);
}

ExternalPotentialPtr Registry::make_external_potential(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_external_potentials, type, "external potential", msg)(sys, msg, params);
}

BondPotentialPtr Registry::make_bond_potential(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_bond_potentials, type, "bond potential", msg)(sys, msg, params);
}

AnglePotentialPtr Registry::make_angle_potential(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_angle_potentials, type, "angle potential", msg)(sys, msg, params);
}

PairAlignPtr Registry::make_pair_aligner(const string& type, SystemPtr sys, NeighbourListPtr nlist, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_pair_aligners, type, "pair aligner", msg)(sys, msg, nlist, params);
}

ExternalAlignPtr Registry::make_external_aligner(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_external_aligners, type, "external aligner", msg)(sys, msg, params);
}

IntegratorPtr Registry::make_integrator(const string& type, SystemPtr sys, PotentialPtr pot, AlignerPtr align,
                                        NeighbourListPtr nlist, ConstrainerPtr constraint, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  auto& f = lookup(m_integrators, type, "integrator", msg);
  return f(sys, msg, pot, align, nlist, constraint, make_value("temperature_control", msg, params), params);
}

PopulationPtr Registry::make_population(const string& type, SystemPtr sys, pairs_type& params)
{
  MessengerPtr msg = sys->get_messenger();
  return lookup(m_populations, type, "population", msg)(sys, msg, params);
}

std::map<string, std::vector<string>> Registry::available() const
{
  return {
    {"constraint", keys(m_constraints)},
    {"pair_potential", keys(m_pair_potentials)},
    {"external_potential", keys(m_external_potentials)},
    {"bond_potential", keys(m_bond_potentials)},
    {"angle_potential", keys(m_angle_potentials)},
    {"pair_aligner", keys(m_pair_aligners)},
    {"external_aligner", keys(m_external_aligners)},
    {"integrator", keys(m_integrators)},
    {"population", keys(m_populations)},
    {"value_control", keys(m_values)},
  };
}
