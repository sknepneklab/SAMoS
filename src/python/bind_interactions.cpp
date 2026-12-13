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
 * \file bind_interactions.cpp
 * \brief Python bindings for Constrainer, Potential and Aligner.
 *
 * Every add_* / set_*_params method takes the object type (or name) first,
 * then its parameters as a dict and/or keyword arguments.
 */

#include "bind_common.hpp"
#include "registry.hpp"

namespace
{
  // Shorthand for the "type, params=None, /, **kwargs" signature
  #define SAMOS_PARAMS_ARGS "type"_a, "params"_a = nb::none(), "kwargs"_a

  void info(SystemPtr sys, const std::string& text) { sys->get_messenger()->msg(Messenger::INFO, text); }
}

void export_interactions(nb::module_& m)
{
  // ---------------------------------------------------------------- Constrainer
  nb::class_<Constrainer>(m, "Constrainer", "Holds the constraints that keep particles on a surface.")
    .def(nb::new_([](SystemPtr sys) { return std::make_shared<Constrainer>(sys, sys->get_messenger()); }), "system"_a)
    .def("add", [](Constrainer& c, const std::string& type, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           SystemPtr sys = c.get_system();
           c.add_constraint(type, registry().make_constraint(type, sys, p));
           info(sys, "Adding constraint of type " + type + ".");
           // Make sure all particles lie on the constraint
           for (int i = 0; i < sys->size(); i++) c.enforce(sys->get_particle(i));
         }, SAMOS_PARAMS_ARGS, "Add a constraint, e.g. add('sphere', r=10).")
    .def("enforce", [](Constrainer& c)
         {
           SystemPtr sys = c.get_system();
           for (int i = 0; i < sys->size(); i++) c.enforce(sys->get_particle(i));
         }, "Project all particles onto the constraints.");

  // ------------------------------------------------------------------ Potential
  nb::class_<Potential>(m, "Potential", "Holds all pair, external, bond and angle potentials.")
    .def(nb::new_([](SystemPtr sys) { return std::make_shared<Potential>(sys, sys->get_messenger()); }), "system"_a)
    .def("add_pair", [](Potential& pot, const std::string& type, NeighbourListPtr nlist, nb::handle params, nb::kwargs kw)
         {
           if (!nlist) throw std::invalid_argument("Pair potentials need a NeighbourList.");
           pairs_type p = to_params(params, kw);
           pot.add_pair_potential(type, registry().make_pair_potential(type, pot.get_system(), nlist, p));
           info(pot.get_system(), "Added " + type + " to the list of pair potentials.");
         }, "type"_a, "nlist"_a, "params"_a = nb::none(), "kwargs"_a,
         "Add a pair potential, e.g. add_pair('soft', nlist, k=10.0, a=1.0).")
    .def("add_external", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           pot.add_external_potential(type, registry().make_external_potential(type, pot.get_system(), p));
           info(pot.get_system(), "Added " + type + " to the list of external potentials.");
         }, SAMOS_PARAMS_ARGS, "Add an external potential, e.g. add_external('self_propulsion', alpha=1.0).")
    .def("add_bond", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         {
           if (pot.get_system()->num_bonds() == 0)
             throw std::runtime_error("No bonds defined. Please call System.read_bonds before adding bond potentials.");
           pairs_type p = to_params(params, kw);
           pot.add_bond_potential(type, registry().make_bond_potential(type, pot.get_system(), p));
           info(pot.get_system(), "Added " + type + " to the list of bond potentials.");
         }, SAMOS_PARAMS_ARGS)
    .def("add_angle", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         {
           if (pot.get_system()->num_angles() == 0)
             throw std::runtime_error("No angles defined. Please call System.read_angles before adding angle potentials.");
           pairs_type p = to_params(params, kw);
           pot.add_angle_potential(type, registry().make_angle_potential(type, pot.get_system(), p));
           info(pot.get_system(), "Added " + type + " to the list of angle potentials.");
         }, SAMOS_PARAMS_ARGS)
    .def("set_pair_params", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); pot.add_pair_potential_parameters(type, p); }, SAMOS_PARAMS_ARGS,
         "Set parameters for a pair of types, e.g. set_pair_params('soft', type_1=1, type_2=2, k=5.0).")
    .def("set_pair_type_params", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); pot.add_pair_type_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("set_external_params", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); pot.add_external_potential_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("set_bond_params", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); pot.add_bond_potential_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("set_angle_params", [](Potential& pot, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); pot.add_angle_potential_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("compute", [](Potential& pot) { pot.compute(pot.get_system()->get_integrator_step()); },
         "Compute all forces and energies.")
    .def("pair_energy", &Potential::compute_pair_potential_energy_of_type, "type"_a)
    .def("external_energy", &Potential::compute_external_potential_energy_of_type, "type"_a)
    .def("bond_energy", &Potential::compute_bond_potential_energy_of_type, "type"_a)
    .def("angle_energy", &Potential::compute_angle_potential_energy_of_type, "type"_a)
    .def_prop_ro("need_nlist", &Potential::need_nlist);

  // -------------------------------------------------------------------- Aligner
  nb::class_<Aligner>(m, "Aligner", "Holds all pairwise and external alignment interactions.")
    .def(nb::new_([](SystemPtr sys) { return std::make_shared<Aligner>(sys, sys->get_messenger()); }), "system"_a)
    .def("add_pair", [](Aligner& a, const std::string& type, NeighbourListPtr nlist, nb::handle params, nb::kwargs kw)
         {
           if (!nlist) throw std::invalid_argument("Pair aligners need a NeighbourList.");
           pairs_type p = to_params(params, kw);
           a.add_pair_align(type, registry().make_pair_aligner(type, a.get_system(), nlist, p));
           info(a.get_system(), "Added " + type + " to the list of pairwise aligners.");
         }, "type"_a, "nlist"_a, "params"_a = nb::none(), "kwargs"_a,
         "Add a pairwise alignment, e.g. add_pair('polar', nlist, J=1.0).")
    .def("add_external", [](Aligner& a, const std::string& type, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           a.add_external_align(type, registry().make_external_aligner(type, a.get_system(), p));
           info(a.get_system(), "Added " + type + " to the list of external aligners.");
         }, SAMOS_PARAMS_ARGS)
    .def("set_pair_params", [](Aligner& a, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); a.add_pair_align_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("set_external_params", [](Aligner& a, const std::string& type, nb::handle params, nb::kwargs kw)
         { pairs_type p = to_params(params, kw); a.add_external_align_parameters(type, p); }, SAMOS_PARAMS_ARGS)
    .def("compute", &Aligner::compute)
    .def("pair_energy", &Aligner::compute_pair_alignment_energy_of_type, "type"_a)
    .def_prop_ro("need_nlist", &Aligner::need_nlist);
}
