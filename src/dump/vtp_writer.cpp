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
 * \file vtp_writer.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief Implementation of the light-weight VTP writer.
 */

#include "vtp_writer.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

namespace samos
{

namespace
{
  //! Escape characters that are not allowed in XML attribute values
  std::string xml_escape(const std::string& value)
  {
    std::string escaped;
    for (char c : value)
    {
      switch (c)
      {
        case '&':  escaped += "&amp;";  break;
        case '<':  escaped += "&lt;";   break;
        case '>':  escaped += "&gt;";   break;
        case '"':  escaped += "&quot;"; break;
        case '\'': escaped += "&apos;"; break;
        default:   escaped += c;
      }
    }
    return escaped;
  }

  //! Write a floating point number. Non-finite values are written in the form understood by VTK readers.
  void write_double(std::ostream& out, double value)
  {
    if (std::isnan(value))
      out << "nan";
    else if (std::isinf(value))
      out << (value > 0 ? "inf" : "-inf");
    else
      out << value;
  }
}

// ---------------------------------------------------------------- VtpArray

VtpArray::VtpArray(const std::string& name, Type type, int components) : m_name(name),
                                                                          m_type(type),
                                                                          m_components(components)
{
  if (name.empty())
    throw std::runtime_error("VTP: data arrays must have a name.");
  if (components <= 0)
    throw std::runtime_error("VTP: array '"+name+"' must have a positive number of components.");
}

void VtpArray::wrong_tuple_size(int n) const
{
  throw std::runtime_error("VTP: array '"+m_name+"' has "+std::to_string(m_components)+
                           " components per tuple, but "+std::to_string(n)+" values were given.");
}

void VtpArray::append_tuple(const double* values)
{
  m_values.insert(m_values.end(), values, values + m_components);
}

void VtpArray::append_copy(std::size_t tuple)
{
  if (tuple >= this->tuples())
    throw std::runtime_error("VTP: array '"+m_name+"' has no tuple "+std::to_string(tuple)+" to copy.");
  for (int c = 0; c < m_components; c++)
    m_values.push_back(m_values[tuple*m_components + c]);
}

void VtpArray::validate(std::size_t tuples) const
{
  if (m_values.size() != tuples*static_cast<std::size_t>(m_components))
    throw std::runtime_error("VTP: array '"+m_name+"' holds "+std::to_string(this->tuples())+
                             " tuples, but "+std::to_string(tuples)+" are required.");
}

void VtpArray::write(std::ostream& out) const
{
  out << "        <DataArray type=\"" << (m_type == Type::Int32 ? "Int32" : "Float64")
      << "\" Name=\"" << xml_escape(m_name) << "\" NumberOfComponents=\"" << m_components
      << "\" NumberOfTuples=\"" << this->tuples() << "\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < m_values.size(); i++)
  {
    if (m_type == Type::Int32)
    {
      double v = m_values[i];
      if (!(v >= std::numeric_limits<std::int32_t>::min() && v <= std::numeric_limits<std::int32_t>::max()))
        throw std::runtime_error("VTP: value of the integer array '"+m_name+"' is out of range.");
      out << static_cast<std::int32_t>(v);
    }
    else
      write_double(out, m_values[i]);
    out << ((i + 1) % m_components == 0 ? '\n' : ' ');
  }
  out << "        </DataArray>\n";
}

// --------------------------------------------------------------- VtpArrays

VtpArrayPtr VtpArrays::add(const std::string& name, VtpArray::Type type, int components)
{
  if (this->has(name))
    throw std::runtime_error("VTP: duplicate data array '"+name+"'.");
  m_arrays.push_back(std::make_shared<VtpArray>(name, type, components));
  return m_arrays.back();
}

VtpArrayPtr VtpArrays::get(const std::string& name) const
{
  for (const VtpArrayPtr& a : m_arrays)
    if (a->name() == name)
      return a;
  throw std::runtime_error("VTP: there is no data array '"+name+"'.");
}

bool VtpArrays::has(const std::string& name) const
{
  for (const VtpArrayPtr& a : m_arrays)
    if (a->name() == name)
      return true;
  return false;
}

void VtpArrays::validate(std::size_t tuples) const
{
  for (const VtpArrayPtr& a : m_arrays)
    a->validate(tuples);
}

void VtpArrays::write(std::ostream& out, const std::string& tag) const
{
  if (m_arrays.empty())
    return;
  out << "      <" << tag << ">\n";
  for (const VtpArrayPtr& a : m_arrays)
    a->write(out);
  out << "      </" << tag << ">\n";
}

// --------------------------------------------------------------- VtpPoints

std::size_t VtpPoints::add(double x, double y, double z)
{
  m_coords.push_back(x);
  m_coords.push_back(y);
  m_coords.push_back(z);
  return this->size() - 1;
}

void VtpPoints::write(std::ostream& out) const
{
  out << "      <Points>\n"
         "        <DataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < m_coords.size(); i += 3)
  {
    write_double(out, m_coords[i]);     out << ' ';
    write_double(out, m_coords[i+1]);   out << ' ';
    write_double(out, m_coords[i+2]);   out << '\n';
  }
  out << "        </DataArray>\n      </Points>\n";
}

// ---------------------------------------------------------------- VtpCells

void VtpCells::add(const std::vector<std::int64_t>& points)
{
  if (points.size() < m_min_points)
    throw std::runtime_error("VTP: a cell needs at least "+std::to_string(m_min_points)+" points.");
  m_connectivity.insert(m_connectivity.end(), points.begin(), points.end());
  m_offsets.push_back(static_cast<std::int64_t>(m_connectivity.size()));
}

void VtpCells::validate(std::size_t points) const
{
  for (std::int64_t i : m_connectivity)
    if (i < 0 || static_cast<std::size_t>(i) >= points)
      throw std::runtime_error("VTP: cell connectivity refers to point "+std::to_string(i)+
                               ", but there are only "+std::to_string(points)+" points.");
}

void VtpCells::write(std::ostream& out, const std::string& tag) const
{
  out << "      <" << tag << ">\n"
         "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
  std::size_t start = 0;
  for (std::int64_t end : m_offsets)
  {
    for (std::size_t i = start; i < static_cast<std::size_t>(end); i++)
      out << m_connectivity[i] << (i + 1 < static_cast<std::size_t>(end) ? ' ' : '\n');
    start = static_cast<std::size_t>(end);
  }
  out << "        </DataArray>\n"
         "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < m_offsets.size(); i++)
    out << m_offsets[i] << ((i + 1) % 10 == 0 || i + 1 == m_offsets.size() ? '\n' : ' ');
  out << "        </DataArray>\n      </" << tag << ">\n";
}

// --------------------------------------------------------------- VtpWriter

void VtpWriter::validate() const
{
  lines.validate(points.size());
  polygons.validate(points.size());
  point_data.validate(points.size());
  cell_data.validate(lines.size() + polygons.size());
}

void VtpWriter::write(std::ostream& out) const
{
  this->validate();
  std::locale old_locale = out.imbue(std::locale::classic());
  std::streamsize old_precision = out.precision(std::numeric_limits<double>::max_digits10);
  out << "<?xml version=\"1.0\"?>\n"
         "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
         "  <PolyData>\n";
  if (!field_data.arrays().empty())
  {
    // Field data arrays have arbitrary length, so the indentation follows the other arrays
    out << "    <FieldData>\n";
    for (const VtpArrayPtr& a : field_data.arrays())
      a->write(out);
    out << "    </FieldData>\n";
  }
  out << "    <Piece NumberOfPoints=\"" << points.size() << "\" NumberOfVerts=\"0\" NumberOfLines=\"" << lines.size()
      << "\" NumberOfStrips=\"0\" NumberOfPolys=\"" << polygons.size() << "\">\n";
  point_data.write(out, "PointData");
  cell_data.write(out, "CellData");
  points.write(out);
  if (lines.size() > 0)
    lines.write(out, "Lines");
  if (polygons.size() > 0)
    polygons.write(out, "Polys");
  out << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
  out.precision(old_precision);
  out.imbue(old_locale);
}

void VtpWriter::write(const std::string& filename) const
{
  this->validate();   // check before the file is touched
  std::ofstream out(filename);
  if (!out)
    throw std::runtime_error("VTP: cannot open output file "+filename+".");
  this->write(out);
  out.close();
  if (!out)
    throw std::runtime_error("VTP: failed writing output file "+filename+".");
}

}  // namespace samos
