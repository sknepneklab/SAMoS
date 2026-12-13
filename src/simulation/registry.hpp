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
 * \file registry.hpp
 * \brief Global registry of all class factories (constraints, potentials, integrators, ...).
 *
 * Objects are created by name, e.g. registry().make_pair_potential("soft", ...).
 * An unknown name raises an exception listing the available names.
 */

#ifndef __REGISTRY_HPP__
#define __REGISTRY_HPP__

#include <map>
#include <string>
#include <vector>

#include "factory_types.hpp"

class Registry
{
public:
  ConstraintPtr make_constraint(const std::string& type, SystemPtr, pairs_type&);
  PairPotentialPtr make_pair_potential(const std::string& type, SystemPtr, NeighbourListPtr, pairs_type&);
  ExternalPotentialPtr make_external_potential(const std::string& type, SystemPtr, pairs_type&);
  BondPotentialPtr make_bond_potential(const std::string& type, SystemPtr, pairs_type&);
  AnglePotentialPtr make_angle_potential(const std::string& type, SystemPtr, pairs_type&);
  PairAlignPtr make_pair_aligner(const std::string& type, SystemPtr, NeighbourListPtr, pairs_type&);
  ExternalAlignPtr make_external_aligner(const std::string& type, SystemPtr, pairs_type&);
  IntegratorPtr make_integrator(const std::string& type, SystemPtr, PotentialPtr, AlignerPtr, NeighbourListPtr, ConstrainerPtr, pairs_type&);
  PopulationPtr make_population(const std::string& type, SystemPtr, pairs_type&);
  //! Value control (e.g. "constant", "linear") selected by \p key in \p params, default "constant"
  ValuePtr make_value(const std::string& key, MessengerPtr, pairs_type&);

  //! Names of all registered types, keyed by category
  std::map<std::string, std::vector<std::string>> available() const;

private:
  friend Registry& registry();
  Registry();

  ConstraintMap m_constraints;
  PairPotentialMap m_pair_potentials;
  ExternalPotentialMap m_external_potentials;
  IntegratorMap m_integrators;
  PairAlignerMap m_pair_aligners;
  ExternalAlignerMap m_external_aligners;
  PopulationMap m_populations;
  BondPotentialMap m_bond_potentials;
  AnglePotentialMap m_angle_potentials;
  ValueMap m_values;
};

//! \return the global registry
Registry& registry();

#endif
