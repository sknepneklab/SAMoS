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
 * \file managers.cpp
 * \brief Implementation of IntegratorManager and PopulationManager.
 */

#include "managers.hpp"
#include "registry.hpp"

#include <stdexcept>

using std::string;

namespace
{
  string group_of(pairs_type& params)
  {
    auto it = params.find("group");
    return (it == params.end()) ? string("all") : it->second;
  }

  [[noreturn]] void fail(MessengerPtr msg, const string& text)
  {
    msg->msg(Messenger::ERROR, text);
    throw std::runtime_error(text);
  }
}

// ---------------------------------------------------------------------------
// IntegratorManager
// ---------------------------------------------------------------------------

string IntegratorManager::add(const string& type, pairs_type params)
{
  MessengerPtr msg = m_system->get_messenger();
  if (!m_constraints)
    fail(msg, "Constraint has not been defined. Please add a constraint before adding integrators.");
  if (m_system->get_integrator_step() <= 0.0)
    fail(msg, "Simulation timestep has not been defined. Please set it (set_dt) before adding integrators.");
  string group = group_of(params);
  string key = type + "_" + group;
  if (m_integrators.find(key) != m_integrators.end())
    fail(msg, "Integrator of type " + type + " (for group " + group + ") already exists. You need to remove the old one first.");
  m_integrators[key] = registry().make_integrator(type, m_system, m_potential, m_aligner, m_nlist, m_constraints, params);
  msg->msg(Messenger::INFO, "Adding integrator of type " + type + " (for group " + group + ").");
  return key;
}

void IntegratorManager::remove(const string& type, const string& group)
{
  string key = type + "_" + group;
  if (m_integrators.find(key) == m_integrators.end())
    fail(m_system->get_messenger(), "Integrator " + key + " has not been defined. Cannot remove it.");
  m_system->get_messenger()->msg(Messenger::INFO, "Disabling integrator " + key + ".");
  m_integrators.erase(key);
}

IntegratorPtr IntegratorManager::get(const string& type, const string& group) const
{
  auto it = m_integrators.find(type + "_" + group);
  if (it == m_integrators.end())
    fail(m_system->get_messenger(), "Integrator " + type + "_" + group + " has not been defined.");
  return it->second;
}

void IntegratorManager::set_dt(double dt)
{
  if (dt <= 0.0) throw std::invalid_argument("Time step must be positive.");
  m_system->get_messenger()->msg(Messenger::INFO, "Setting global integrator timestep to " + lexical_cast<string>(dt) + ".");
  m_system->set_integrator_step(dt);
}

void IntegratorManager::integrate()
{
  for (auto& it : m_integrators) it.second->integrate();
}

std::vector<string> IntegratorManager::names() const
{
  std::vector<string> r;
  for (const auto& kv : m_integrators) r.push_back(kv.first);
  return r;
}

// ---------------------------------------------------------------------------
// PopulationManager
// ---------------------------------------------------------------------------

string PopulationManager::add(const string& type, pairs_type params)
{
  MessengerPtr msg = m_system->get_messenger();
  string group = group_of(params);
  string key = type + "_" + group;
  if (m_populations.find(key) != m_populations.end())
    fail(msg, "Population control " + type + " (for group " + group + ") already exists. Please remove it first.");
  PopulationPtr pop = registry().make_population(type, m_system, params);
  if (m_nlist) pop->set_nlist(m_nlist);
  m_populations[key] = pop;
  msg->msg(Messenger::INFO, "Adding population of type " + type + " (for group " + group + ").");
  return key;
}

void PopulationManager::remove(const string& type, const string& group)
{
  string key = type + "_" + group;
  if (m_populations.find(key) == m_populations.end())
    fail(m_system->get_messenger(), "Population " + key + " has not been defined. Cannot remove it.");
  m_system->get_messenger()->msg(Messenger::INFO, "Disabling population " + key + ".");
  m_populations.erase(key);
}

std::vector<string> PopulationManager::names() const
{
  std::vector<string> r;
  for (const auto& kv : m_populations) r.push_back(kv.first);
  return r;
}

int PopulationManager::apply(int time_step, NeighbourListPtr nlist, bool nlist_needed)
{
  int builds = 0;
  auto rebuild_if_forced = [&](bool allow_rescale)
  {
    if (m_system->get_force_nlist_rebuild() && nlist_needed && nlist)
    {
      if (allow_rescale && m_system->get_nlist_rescale() != 1.0)
        nlist->rescale_cutoff(m_system->get_nlist_rescale());
      else
        nlist->build();
      builds++;
      m_system->set_force_nlist_rebuild(false);
      if (allow_rescale) m_system->set_nlist_rescale(1.0);
    }
  };
  for (auto& it : m_populations)
  {
    it.second->divide(time_step);
    rebuild_if_forced(false);
    it.second->remove(time_step);
    rebuild_if_forced(false);
    it.second->grow(time_step);
    rebuild_if_forced(true);
    it.second->elongate(time_step);
    rebuild_if_forced(true);
  }
  return builds;
}
