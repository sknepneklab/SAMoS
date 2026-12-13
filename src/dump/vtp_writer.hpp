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
 * \file vtp_writer.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief Light-weight writer for VTK XML PolyData (VTP) files.
 *
 * The writer produces ASCII VTP files that can be read by ParaView and VTK
 * without depending on the VTK library. It follows the design of the native
 * VTP writer of the Active Junction Model (AJM) code.
 *
 * A file consists of points, lines (open polylines) and polygons, together with
 * data arrays associated with the points (PointData), cells (CellData) and the
 * whole data set (FieldData). In VTK, cell data refer to lines first and then
 * to polygons, so every cell array has to hold one tuple for each line followed
 * by one tuple for each polygon. All sizes are checked before the file is written.
 */

#ifndef __VTP_WRITER_HPP__
#define __VTP_WRITER_HPP__

#include <cstddef>
#include <cstdint>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace samos
{

/*! A named data array with a fixed number of components per tuple.
 *  Values are stored as doubles and written either as 32-bit integers or
 *  64-bit floating point numbers.
 */
class VtpArray
{
public:

  //! Type of the values as written to the file
  enum class Type { Int32, Float64 };

  //! Construct an array
  //! \param name Name of the array (as shown in ParaView)
  //! \param type Type of the values
  //! \param components Number of components per tuple (e.g., 3 for vectors and 9 for tensors)
  VtpArray(const std::string& name, Type type, int components = 1);

  //! Append a single tuple given by its components
  template<typename... Values>
  void append(Values... values)
  {
    static_assert(sizeof...(Values) > 0, "VtpArray::append needs at least one value.");
    if (static_cast<int>(sizeof...(Values)) != m_components)
      this->wrong_tuple_size(static_cast<int>(sizeof...(Values)));
    m_values.insert(m_values.end(), {static_cast<double>(values)...});
  }

  //! Append a tuple stored in a contiguous array of m_components values
  void append_tuple(const double* values);

  //! Append a copy of the tuple with a given index (used for periodic images of points)
  void append_copy(std::size_t tuple);

  //! \return name of the array
  const std::string& name() const { return m_name; }

  //! \return number of components per tuple
  int components() const { return m_components; }

  //! \return number of tuples stored
  std::size_t tuples() const { return m_values.size()/static_cast<std::size_t>(m_components); }

  //! \return value of a component of a tuple
  double value(std::size_t tuple, int component = 0) const { return m_values[tuple*m_components + component]; }

  //! Check that the array holds exactly a given number of tuples
  void validate(std::size_t tuples) const;

  //! Write the array as a DataArray element
  void write(std::ostream&) const;

private:

  std::string m_name;            //!< Array name
  Type m_type;                   //!< Type of the values written to file
  int m_components;              //!< Number of components per tuple
  std::vector<double> m_values;  //!< Values (tuples stored contiguously)

  [[noreturn]] void wrong_tuple_size(int) const;
};

typedef std::shared_ptr<VtpArray> VtpArrayPtr;

/*! Ordered collection of data arrays that belong to the same association (point, cell or field data).
 *  Array names have to be unique within a collection.
 */
class VtpArrays
{
public:

  //! Create a new array and add it to the collection
  //! \return pointer to the new array
  VtpArrayPtr add(const std::string& name, VtpArray::Type type, int components = 1);

  //! \return array with a given name (throws if it does not exist)
  VtpArrayPtr get(const std::string& name) const;

  //! \return true if an array with a given name exists
  bool has(const std::string& name) const;

  //! \return all arrays in the collection
  const std::vector<VtpArrayPtr>& arrays() const { return m_arrays; }

  //! Check that all arrays hold the same given number of tuples
  void validate(std::size_t tuples) const;

  //! Write all arrays enclosed into an element with a given tag (PointData, CellData or FieldData)
  void write(std::ostream&, const std::string& tag) const;

private:

  std::vector<VtpArrayPtr> m_arrays;   //!< Arrays in the order they were added
};

//! Coordinates of the points of a PolyData set
class VtpPoints
{
public:

  //! Add a point
  //! \return index of the new point
  std::size_t add(double x, double y, double z);

  //! \return number of points
  std::size_t size() const { return m_coords.size()/3; }

  //! Write the Points element
  void write(std::ostream&) const;

private:

  std::vector<double> m_coords;   //!< x, y, z coordinates of all points
};

//! Cells of the same kind (lines or polygons) given by the indices of their points
class VtpCells
{
public:

  //! Construct a cell collection
  //! \param min_points Minimum number of points per cell (2 for lines, 3 for polygons)
  explicit VtpCells(std::size_t min_points) : m_min_points(min_points) { }

  //! Add a cell
  void add(const std::vector<std::int64_t>& points);

  //! \return number of cells
  std::size_t size() const { return m_offsets.size(); }

  //! Check that all point indices refer to existing points
  void validate(std::size_t points) const;

  //! Write cells as an element with a given tag (Lines or Polys)
  void write(std::ostream&, const std::string& tag) const;

private:

  std::size_t m_min_points;                  //!< Smallest allowed number of points per cell
  std::vector<std::int64_t> m_connectivity;  //!< Point indices of all cells
  std::vector<std::int64_t> m_offsets;       //!< End of each cell in the connectivity array
};

/*! A PolyData data set that can be written into a VTP file.
 *  Point data arrays have one tuple per point; cell data arrays have one tuple
 *  per line followed by one tuple per polygon; field data arrays are arbitrary.
 */
class VtpWriter
{
public:

  VtpPoints points;               //!< Points
  VtpCells lines{2};              //!< Lines (each connects two or more points)
  VtpCells polygons{3};           //!< Polygons (each has at least three points)
  VtpArrays point_data;           //!< Data associated with points
  VtpArrays cell_data;            //!< Data associated with lines and polygons (in that order)
  VtpArrays field_data;           //!< Data associated with the whole data set (e.g., time)

  //! Check consistency of the data set (throws runtime_error if it is not consistent)
  void validate() const;

  //! Write the data set into a stream
  void write(std::ostream&) const;

  //! Write the data set into a file (throws runtime_error on failure)
  void write(const std::string& filename) const;
};

}  // namespace samos

#endif
