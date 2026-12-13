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
 * \file module.cpp
 * \brief Definition of the compiled module samos._samos.
 */

#include "bind_common.hpp"
#include "registry.hpp"

NB_MODULE(_samos, m)
{
  m.doc() = "SAMoS (Soft Active Matter on Surfaces): compiled core.";

  export_core(m);
  export_interactions(m);
  export_simulation(m);

  m.def("check_configuration", [](const std::string& text, const std::string& source)
        { samos::parse_configuration(text, source); },
        "text"_a, "source"_a = "configuration",
        "Validate a JSON configuration given as a string. Raises RuntimeError with the location of the first problem.");

  m.def("available", []() { return registry().available(); },
        "All registered object types (constraints, potentials, aligners, integrators, populations), keyed by category.");

#ifdef HAS_CGAL
  m.attr("has_cgal") = true;
#else
  m.attr("has_cgal") = false;
#endif
}
