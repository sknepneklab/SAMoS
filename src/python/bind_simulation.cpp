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
 * \file bind_simulation.cpp
 * \brief Python bindings for IntegratorManager, PopulationManager, Dump, Logger and Simulation.
 */

#include "bind_common.hpp"
#include "simulation.hpp"

namespace
{
  using Array2d = nb::ndarray<nb::numpy, double, nb::ndim<2>>;
  
  //! Copy of a row-major matrix as a numpy array
  Array2d to_array(const std::vector<double>& data, size_t rows, size_t cols)
  {
    double* d = new double[data.size()];
    std::copy(data.begin(), data.end(), d);
    nb::capsule owner(d, [](void* p) noexcept { delete[] static_cast<double*>(p); });
    return Array2d(d, {rows, cols}, owner);
  }
}

void export_simulation(nb::module_& m)
{
  // ---------------------------------------------------------------- Integrators
  nb::class_<Integrator>(m, "Integrator", "An integrator; obtain it with IntegratorManager.get(type, group).");
  
  nb::class_<IntegratorRelVelocityWet, Integrator>(m, "IntegratorRelVelocityWet",
    "Overdamped tissue dynamics with dry and wet (cell-cell) friction (integrator 'rel_velocity_wet').")
    .def("set_type_params", [](IntegratorRelVelocityWet& w, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); w.set_type_parameters(p); }, "params"_a = nb::none(), "kwargs"_a,
         "Friction coefficients of a particle type, e.g. set_type_params(type=2, zeta_cell=2.0, gamma=0.1).")
    .def_prop_ro("diagnostics", [](IntegratorRelVelocityWet& w) { return w.get_diagnostics(); },
         "Diagnostics of the last step: solver iterations and residual, number of gauges (freely translating "
         "components), net force removed from them, dissipated power of each mechanism and the number of rates.")
    .def("friction_forces", [](IntegratorRelVelocityWet& w, const std::string& mechanism)
         {
           const std::vector<double>& f = w.get_friction_forces(mechanism);
           return to_array(f, f.size()/3, 3);
         }, "mechanism"_a = "total", nb::rv_policy::move,
         "Friction forces (-D v) on all particles in the last step for a mechanism: dry, cell_contact, vertex_edge, "
         "cell_shape or total.")
    .def("friction_matrix", [](IntegratorRelVelocityWet& w)
         {
           std::vector<int> particles;
           std::vector<double> D = w.friction_matrix(particles);
           size_t n = 3*particles.size();
           return nb::make_tuple(particles, to_array(D, n, n));
         },
         "The friction matrix D of the current configuration as (particles, D): the indices of the integrated "
         "particles and D with rows and columns (3 i + a) for particle particles[i] and direction a. Dense: use it "
         "for small systems.")
    .def("solve_velocities", [](IntegratorRelVelocityWet& w)
         {
           std::vector<double> v = w.solve_velocities();
           return to_array(v, v.size()/3, 3);
         }, nb::rv_policy::move,
         "Velocities of all particles solving the force balance for the current forces, without moving them.");

  // ---------------------------------------------------------- IntegratorManager
  nb::class_<IntegratorManager>(m, "IntegratorManager",
    "Holds all integrators. An integrator is identified by its type and group, e.g. 'brownian_all'.")
    .def(nb::new_([](SystemPtr sys, ConstrainerPtr c, PotentialPtr pot, AlignerPtr al, NeighbourListPtr nl)
         { return std::make_shared<IntegratorManager>(sys, c, pot, al, nl); }),
         "system"_a, "constraints"_a, "potential"_a.none() = nb::none(), "aligner"_a.none() = nb::none(),
         "nlist"_a.none() = nb::none())
    .def("add", [](IntegratorManager& im, const std::string& type, nb::handle params, nb::kwargs kw)
         { return im.add(type, to_params(params, kw)); },
         "name"_a, "params"_a = nb::none(), "kwargs"_a,
         "Add an integrator, e.g. add('brownian', seed=1, mu=1.0, v0=0.5, group='active'). Returns its name.")
    .def("remove", &IntegratorManager::remove, "type"_a, "group"_a = "all")
    .def("get", &IntegratorManager::get, "type"_a, "group"_a = "all",
         "The integrator of a type for a group, e.g. get('rel_velocity_wet').")
    .def("set_dt", &IntegratorManager::set_dt, "dt"_a, "Set the integration time step (before adding integrators).")
    .def_prop_ro("dt", &IntegratorManager::get_dt)
    .def_prop_ro("names", &IntegratorManager::names)
    .def("integrate", &IntegratorManager::integrate, "Advance all integrators by one step.")
    .def_prop_rw("constraints", &IntegratorManager::get_constraints, &IntegratorManager::set_constraints)
    .def_prop_rw("potential", &IntegratorManager::get_potential, &IntegratorManager::set_potential, nb::for_setter(nb::arg("potential").none()))
    .def_prop_rw("aligner", &IntegratorManager::get_aligner, &IntegratorManager::set_aligner, nb::for_setter(nb::arg("aligner").none()))
    .def_prop_rw("nlist", &IntegratorManager::get_nlist, &IntegratorManager::set_nlist, nb::for_setter(nb::arg("nlist").none()));

  // ---------------------------------------------------------- PopulationManager
  nb::class_<PopulationManager>(m, "PopulationManager", "Population control: division, death, growth, elongation.")
    .def(nb::new_([](SystemPtr sys, NeighbourListPtr nl) { return std::make_shared<PopulationManager>(sys, nl); }),
         "system"_a, "nlist"_a.none() = nb::none())
    .def("add", [](PopulationManager& pm, const std::string& type, nb::handle params, nb::kwargs kw)
         { return pm.add(type, to_params(params, kw)); },
         "name"_a, "params"_a = nb::none(), "kwargs"_a)
    .def("remove", &PopulationManager::remove, "type"_a, "group"_a = "all")
    .def_prop_ro("names", &PopulationManager::names)
    .def_prop_rw("nlist", &PopulationManager::get_nlist, &PopulationManager::set_nlist, nb::for_setter(nb::arg("nlist").none()));

  // ----------------------------------------------------------------------- Dump
  nb::class_<Dump>(m, "Dump", "Writes the state of the system to files (xyz, full, vtp, dcd, ...).")
    .def(nb::new_([](SystemPtr sys, const std::string& name, NeighbourListPtr nl, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           auto d = std::make_shared<Dump>(sys, sys->get_messenger(), nl, name, p);
           sys->get_messenger()->msg(Messenger::INFO, "Adding dump to file " + name + ".");
           return d;
         }),
         "system"_a, "name"_a, "nlist"_a.none() = nb::none(), "params"_a = nb::none(), "kwargs"_a,
         "Dump(system, name, nlist=None, **options), e.g. Dump(sys, 'out', type='full', freq=1000, multi=True, coordinate=True).")
    .def("dump", &Dump::dump, "step"_a, "Write the output for time step `step` (subject to start and freq).");

  // --------------------------------------------------------------------- Logger
  nb::class_<Logger>(m, "Logger", "Writes scalar quantities (energies, velocities, ...) to a log file.")
    .def(nb::new_([](SystemPtr sys, const std::string& name, PotentialPtr pot, AlignerPtr al, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           auto l = std::make_shared<Logger>(sys, sys->get_messenger(), pot, al, name, p);
           sys->get_messenger()->msg(Messenger::INFO, "Adding logger to file " + name + ".");
           return l;
         }),
         "system"_a, "name"_a, "potential"_a.none() = nb::none(), "aligner"_a.none() = nb::none(),
         "params"_a = nb::none(), "kwargs"_a,
         "Logger(system, name, potential=None, aligner=None, **options), e.g. Logger(sys, 'sim.log', pot, freq=100, soft_energy=True).")
    .def("log", &Logger::log);

  // ----------------------------------------------------------------- Simulation
  nb::class_<Simulation>(m, "Simulation", "Runs the time-stepping loop.")
    .def(nb::new_([](SystemPtr sys, IntegratorManagerPtr im, ConstrainerPtr c, PotentialPtr pot, AlignerPtr al,
                     NeighbourListPtr nl, PopulationManagerPtr pm)
         { return std::make_shared<Simulation>(sys, im, c, pot, al, nl, pm); }),
         "system"_a, "integrators"_a, "constraints"_a, "potential"_a.none() = nb::none(), "aligner"_a.none() = nb::none(),
         "nlist"_a.none() = nb::none(), "populations"_a.none() = nb::none())
    .def("add_dump", &Simulation::add_dump, "dump"_a)
    .def("add_log", &Simulation::add_log, "log"_a)
    .def("clear_dumps", &Simulation::clear_dumps)
    .def("clear_logs", &Simulation::clear_logs)
    .def("run",
         [](Simulation& sim, int steps, bool verbose)
         {
           // Release the GIL while integrating, re-acquire it periodically so Ctrl-C works
           auto check = []()
           {
             nb::gil_scoped_acquire gil;
             if (PyErr_CheckSignals() != 0) throw nb::python_error();
           };
           nb::gil_scoped_release release;
           sim.run(steps, verbose, check);
         },
         "steps"_a, "verbose"_a = true,
         "Run for `steps` time steps (the loop includes both end points, as in the original SAMoS).")
    .def_prop_rw("time_step", &Simulation::get_time_step, &Simulation::set_time_step,
                 "Cumulative time step over all runs.")
    .def_prop_ro("system", &Simulation::get_system)
    .def_prop_rw("integrators", &Simulation::get_integrators, &Simulation::set_integrators)
    .def_prop_rw("constraints", &Simulation::get_constraints, &Simulation::set_constraints)
    .def_prop_rw("potential", &Simulation::get_potential, &Simulation::set_potential, nb::for_setter(nb::arg("potential").none()))
    .def_prop_rw("aligner", &Simulation::get_aligner, &Simulation::set_aligner, nb::for_setter(nb::arg("aligner").none()))
    .def_prop_rw("nlist", &Simulation::get_nlist, &Simulation::set_nlist, nb::for_setter(nb::arg("nlist").none()))
    .def_prop_rw("populations", &Simulation::get_populations, &Simulation::set_populations, nb::for_setter(nb::arg("populations").none()));
}
