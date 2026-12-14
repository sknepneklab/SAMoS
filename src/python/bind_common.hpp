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
 * \file bind_common.hpp
 * \brief Helpers shared by all nanobind binding files.
 */

#ifndef __BIND_COMMON_HPP__
#define __BIND_COMMON_HPP__

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/list.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "samos.hpp"

namespace nb = nanobind;
using namespace nb::literals;

/*! Convert one Python value to a SAMoS parameter string.
 *  True -> "" (a flag); integers and integral floats -> "123"; other floats -> shortest repr;
 *  everything else -> str(value). Returns false if the parameter should be omitted (None/False).
 */
inline bool param_to_string(nb::handle value, std::string& out)
{
  if (value.is_none()) return false;
  if (PyBool_Check(value.ptr()))
  {
    if (value.ptr() == Py_False) return false;
    out = "";
    return true;
  }
  if (PyUnicode_Check(value.ptr()))
  {
    out = nb::cast<std::string>(value);
    return true;
  }
  if (PyList_Check(value.ptr()) || PyTuple_Check(value.ptr()) || nb::hasattr(value, "tolist"))
  {
    // Sequences (e.g., friction eigenvalues [1.0, 2.0, inf]) are passed as space separated values
    nb::object seq = nb::hasattr(value, "tolist") ? value.attr("tolist")() : nb::borrow(value);
    if (PyList_Check(seq.ptr()) || PyTuple_Check(seq.ptr()))
    {
      out = "";
      for (nb::handle item : seq)
      {
        std::string s;
        if (!param_to_string(item, s) || s.empty())
          throw nb::value_error("Sequence parameters can only contain numbers or strings.");
        out += (out.empty() ? "" : " ") + s;
      }
      return true;
    }
  }
  if (PyIndex_Check(value.ptr()))  // int and numpy integers
  {
    nb::object index = nb::steal(PyNumber_Index(value.ptr()));
    if (!index.is_valid()) throw nb::python_error();
    out = nb::cast<std::string>(nb::str(index));
    return true;
  }
  if (PyFloat_Check(value.ptr()) || nb::hasattr(value, "__float__"))
  {
    double v = PyFloat_AsDouble(value.ptr());
    if (PyErr_Occurred()) throw nb::python_error();
    out = lexical_cast<std::string>(v);
    return true;
  }
  out = nb::cast<std::string>(nb::str(value));
  return true;
}

/*! Merge an optional parameter dict and keyword arguments into the map consumed by SAMoS objects.
 *  A dict is needed for parameter names that are Python keywords (e.g. "lambda").
 */
inline pairs_type to_params(nb::handle params, const nb::kwargs& kwargs = nb::kwargs())
{
  pairs_type p;
  auto absorb = [&p](nb::handle d)
  {
    for (auto item : nb::borrow<nb::dict>(d))
    {
      std::string value;
      if (param_to_string(item.second, value))
        p[nb::cast<std::string>(nb::str(item.first))] = value;
      else
        p.erase(nb::cast<std::string>(nb::str(item.first)));
    }
  };
  if (params.is_valid() && !params.is_none())
  {
    if (!PyDict_Check(params.ptr()))
      throw nb::type_error("Parameters must be given as a dict and/or keyword arguments.");
    absorb(params);
  }
  absorb(kwargs);
  return p;
}

void export_core(nb::module_& m);
void export_interactions(nb::module_& m);
void export_simulation(nb::module_& m);

#endif
