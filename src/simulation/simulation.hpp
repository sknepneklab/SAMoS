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
 * \file simulation.hpp
 * \brief Simulation: runs the time-stepping loop over the objects it is given.
 *
 * The Simulation does not own the physics: it is handed the System, the
 * IntegratorManager and the Constrainer (and optionally Potential, Aligner,
 * NeighbourList, PopulationManager, dumps and logs) and drives them in the
 * same order as the original SAMoS main loop.
 */

#ifndef __SIMULATION_HPP__
#define __SIMULATION_HPP__

#include <functional>
#include <memory>
#include <vector>

#include "samos.hpp"
#include "managers.hpp"

class Simulation
{
public:
  Simulation(SystemPtr sys, IntegratorManagerPtr integrators, ConstrainerPtr constraints,
             PotentialPtr pot = nullptr, AlignerPtr aligner = nullptr, NeighbourListPtr nlist = nullptr,
             PopulationManagerPtr populations = nullptr)
    : m_system(sys), m_integrators(integrators), m_constraints(constraints), m_potential(pot),
      m_aligner(aligner), m_nlist(nlist), m_populations(populations) { }

  void add_dump(DumpPtr d) { m_dumps.push_back(d); }
  void add_log(LoggerPtr l) { m_logs.push_back(l); }
  void clear_dumps() { m_dumps.clear(); }
  void clear_logs() { m_logs.clear(); }

  /*! Run for \p steps time steps (the loop runs steps+1 iterations, as in the original code).
   *  \p check_interrupt, if given, is called every 100 steps and may throw to abort the run. */
  void run(int steps, bool verbose = true, const std::function<void()>& check_interrupt = nullptr);

  int get_time_step() const { return m_time_step; }
  void set_time_step(int step) { m_time_step = step; }

  SystemPtr get_system() const { return m_system; }
  IntegratorManagerPtr get_integrators() const { return m_integrators; }
  ConstrainerPtr get_constraints() const { return m_constraints; }
  PotentialPtr get_potential() const { return m_potential; }
  AlignerPtr get_aligner() const { return m_aligner; }
  NeighbourListPtr get_nlist() const { return m_nlist; }
  PopulationManagerPtr get_populations() const { return m_populations; }
  void set_integrators(IntegratorManagerPtr p) { m_integrators = p; }
  void set_constraints(ConstrainerPtr p) { m_constraints = p; }
  void set_potential(PotentialPtr p) { m_potential = p; }
  void set_aligner(AlignerPtr p) { m_aligner = p; }
  void set_nlist(NeighbourListPtr p) { m_nlist = p; }
  void set_populations(PopulationManagerPtr p) { m_populations = p; }

private:
  SystemPtr m_system;
  IntegratorManagerPtr m_integrators;
  ConstrainerPtr m_constraints;
  PotentialPtr m_potential;
  AlignerPtr m_aligner;
  NeighbourListPtr m_nlist;
  PopulationManagerPtr m_populations;
  std::vector<DumpPtr> m_dumps;
  std::vector<LoggerPtr> m_logs;
  int m_time_step = 0;   //!< Cumulative time step over all runs

  bool nlist_needed() const;
};

typedef std::shared_ptr<Simulation> SimulationPtr;

#endif
