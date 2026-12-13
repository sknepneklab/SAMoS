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
 * \file simulation.cpp
 * \brief The main time-stepping loop (formerly in samos.cpp).
 */

#include "simulation.hpp"

#include <chrono>
#include <iostream>
#include <stdexcept>

using std::string;

bool Simulation::nlist_needed() const
{
  return m_nlist && ((m_potential && m_potential->need_nlist()) || (m_aligner && m_aligner->need_nlist()));
}

void Simulation::run(int steps, bool verbose, const std::function<void()>& check_interrupt)
{
  MessengerPtr msg = m_system->get_messenger();
  if (!m_constraints)
  {
    msg->msg(Messenger::ERROR, "Constraint has not been defined. Cannot run simulation.");
    throw std::runtime_error("Constraint not defined.");
  }
  if (!m_integrators || m_integrators->empty())
  {
    msg->msg(Messenger::ERROR, "Integrator has not been defined. Cannot run simulation.");
    throw std::runtime_error("Integrator not defined.");
  }

  auto start = std::chrono::steady_clock::now();
  msg->msg(Messenger::INFO, "Starting simulation run for " + lexical_cast<string>(steps) + " steps.");
  for (const auto& name : m_integrators->names())
    msg->add_config("run." + name + ".steps", lexical_cast<string>(steps));

  // Precompute forces and torques
  if (m_potential) m_potential->compute(m_system->get_integrator_step());
  if (m_aligner) m_aligner->compute();
  int nlist_builds = 0;
  for (int t = 0; t <= steps; t++)
  {
    m_system->set_step(m_time_step);
    m_system->set_run_step(t);
    if (m_constraints->rescale() && m_nlist)
    {
      m_nlist->build();
      nlist_builds++;
    }
    for (int i = 0; i < m_system->size(); i++)
      m_constraints->enforce(m_system->get_particle(i));
    m_system->reset_forces();
    m_system->reset_torques();
    if (m_potential) m_potential->compute(m_system->get_integrator_step());
    if (m_aligner) m_aligner->compute();
    for (auto& d : m_dumps) d->dump(m_time_step);
    for (auto& l : m_logs) l->log();
    m_integrators->integrate();
    if (m_populations)
      nlist_builds += m_populations->apply(m_time_step, m_nlist, nlist_needed());
    // Check the neighbour list rebuild only if necessary
    if (nlist_needed())
    {
      bool nlist_rebuild = false;
      if (m_system->get_force_nlist_rebuild())
      {
        nlist_rebuild = true;
        m_system->set_force_nlist_rebuild(false);
      }
      else
      {
        for (int i = 0; i < m_system->size(); i++)
          if (m_nlist->need_update(m_system->get_particle(i)))
          {
            nlist_rebuild = true;
            break;
          }
      }
      if (nlist_rebuild)
      {
        m_nlist->build();
        nlist_builds++;
      }
    }
    if (verbose && t % PRINT_EVERY == 0)
      std::cout << "Time step: " << t << "/" << steps << "   cumulative time step : " << m_time_step << std::endl;
    m_time_step++;
    if (check_interrupt && (t % 100 == 0))
      check_interrupt();
  }
  double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  if (nlist_builds > 0)
    msg->msg(Messenger::INFO, "Built neighbour list " + lexical_cast<string>(nlist_builds) + " times. Average number of steps between two builds : " +
                              lexical_cast<string>(static_cast<double>(steps) / nlist_builds) + ".");
  msg->msg(Messenger::INFO, "Run of " + lexical_cast<string>(steps) + " steps took " + lexical_cast<string>(elapsed) + " seconds (" +
                            lexical_cast<string>(elapsed > 0 ? (steps + 1) / elapsed : 0.0) + " steps per second).");
}
