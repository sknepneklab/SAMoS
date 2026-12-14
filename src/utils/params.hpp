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

#include <stdexcept>
#include <vector>

/*! Parse a parameter that holds n numbers (separated by spaces or commas, e.g. "1.0 2.0 inf",
 *  as passed from Python lists). 
 *  \param value parameter value
 *  \param n expected number of values
 *  \param name parameter name (for error messages)
 */
inline std::vector<double> parse_numbers(const std::string& value, std::size_t n, const std::string& name)
{
  std::string s = value;
  for (char& c : s) if (c == ',' || c == '[' || c == ']' || c == '(' || c == ')') c = ' ';
  std::vector<double> out;
  for (const std::string& token : samos::split_line(s))
  {
    if (token.empty()) continue;
    try { out.push_back(samos::lexical_cast<double>(token)); }
    catch (std::exception&) { throw std::runtime_error("Parameter " + name + ": '" + token + "' is not a number."); }
  }
  if (out.size() != n)
    throw std::runtime_error("Parameter " + name + " needs " + std::to_string(n) + " values, got " + std::to_string(out.size()) + ".");
  return out;
}

#endif
