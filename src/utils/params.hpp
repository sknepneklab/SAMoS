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
 * \file params.hpp
 * \brief Parameter container passed to all SAMoS objects.
 *
 * Every potential, integrator, constraint, etc. receives its parameters as
 * a map of (key, value) strings. Flags (switches without a value) are stored
 * with an empty value. This replaces the old Boost Spirit key/value parser;
 * the Python interface now fills this map directly.
 */

#ifndef __PARAMS_HPP__
#define __PARAMS_HPP__

#include <map>
#include <string>

#include "string_utils.hpp"

typedef std::map<std::string, std::string> pairs_type;  //!< Holds (key,value) pairs

#endif
