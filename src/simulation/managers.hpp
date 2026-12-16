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
 * \file managers.hpp
 * \brief IntegratorManager and PopulationManager.
 *
 * Potential, Aligner and Constrainer already act as managers of their
 * respective objects. These two classes play the same role for integrators
 * and population control, which used to live in the main driver.
 * Integrators and populations are identified by "type_group", e.g. "brownian_all".
 */

#ifndef __MANAGERS_HPP__
#define __MANAGERS_HPP__

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "samos.hpp"

class IntegratorManager
{
public:
  IntegratorManager(SystemPtr sys, ConstrainerPtr constraints, PotentialPtr pot = nullptr,
                    AlignerPtr aligner = nullptr, NeighbourListPtr nlist = nullptr)
    : m_system(sys), m_constraints(constraints), m_potential(pot), m_aligner(aligner), m_nlist(nlist) { }

  //! Add an integrator; returns its name ("type_group")
  std::string add(const std::string& type, pairs_type params);
  //! Remove the integrator of the given type acting on the given group
  void remove(const std::string& type, const std::string& group = "all");
  //! The integrator of the given type acting on the given group
  IntegratorPtr get(const std::string& type, const std::string& group = "all") const;
  //! Set the global integration time step
  void set_dt(double dt);
  double get_dt() const { return m_system->get_integrator_step(); }
  //! Advance all integrators by one step
  void integrate();

  std::vector<std::string> names() const;
  bool empty() const { return m_integrators.empty(); }

  SystemPtr get_system() const { return m_system; }
  ConstrainerPtr get_constraints() const { return m_constraints; }
  PotentialPtr get_potential() const { return m_potential; }
  AlignerPtr get_aligner() const { return m_aligner; }
  NeighbourListPtr get_nlist() const { return m_nlist; }
  // Objects passed to integrators added from now on
  void set_constraints(ConstrainerPtr c) { m_constraints = c; }
  void set_potential(PotentialPtr p) { m_potential = p; }
  void set_aligner(AlignerPtr a) { m_aligner = a; }
  void set_nlist(NeighbourListPtr n) { m_nlist = n; }

private:
  SystemPtr m_system;
  ConstrainerPtr m_constraints;
  PotentialPtr m_potential;
  AlignerPtr m_aligner;
  NeighbourListPtr m_nlist;
  std::map<std::string, IntegratorPtr> m_integrators;
};

typedef std::shared_ptr<IntegratorManager> IntegratorManagerPtr;

class PopulationManager
{
public:
  explicit PopulationManager(SystemPtr sys, NeighbourListPtr nlist = nullptr) : m_system(sys), m_nlist(nlist) { }

  std::string add(const std::string& type, pairs_type params);
  void remove(const std::string& type, const std::string& group = "all");
  std::vector<std::string> names() const;
  bool empty() const { return m_populations.empty(); }

  //! Apply division, removal, growth and elongation (rebuilding the neighbour list as needed)
  int apply(int time_step, NeighbourListPtr nlist, bool nlist_needed);

  NeighbourListPtr get_nlist() const { return m_nlist; }
  void set_nlist(NeighbourListPtr n) { m_nlist = n; }

private:
  SystemPtr m_system;
  NeighbourListPtr m_nlist;
  std::map<std::string, PopulationPtr> m_populations;
};

typedef std::shared_ptr<PopulationManager> PopulationManagerPtr;

#endif
