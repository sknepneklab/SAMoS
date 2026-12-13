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
 * \file pvd_writer.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief Implementation of the PVD collection writer.
 */

#include "pvd_writer.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace samos
{

namespace
{
  //! Escape characters that are not allowed in XML attribute values
  std::string xml_escape(const std::string& value)
  {
    std::string escaped;
    for (unsigned char c : value)
    {
      switch (c)
      {
        case '&':  escaped += "&amp;";  break;
        case '<':  escaped += "&lt;";   break;
        case '>':  escaped += "&gt;";   break;
        case '"':  escaped += "&quot;"; break;
        case '\'': escaped += "&apos;"; break;
        default:
          if (c < 32)
            throw std::runtime_error("PVD: file names cannot contain control characters.");
          escaped += static_cast<char>(c);
      }
    }
    return escaped;
  }

  //! \return directory part of a path (including the trailing slash), or an empty string
  std::string directory_of(const std::string& path)
  {
    std::size_t pos = path.find_last_of('/');
    return (pos == std::string::npos) ? std::string() : path.substr(0, pos + 1);
  }
}

PvdWriter::PvdWriter(const std::string& filename) : m_filename(filename)
{
  const std::string ext = ".pvd";
  if (filename.size() <= ext.size() || filename.compare(filename.size() - ext.size(), ext.size(), ext) != 0)
    throw std::runtime_error("PVD: collection file name '"+filename+"' has to end in .pvd.");
}

/*! Snapshots are stored relative to the directory of the collection, so the output
 *  directory can be moved as a whole.
*/
void PvdWriter::record(const std::string& snapshot, double time)
{
  if (!std::isfinite(time))
    throw std::runtime_error("PVD: simulation time has to be finite.");
  if (snapshot == m_filename)
    throw std::runtime_error("PVD: collection and snapshot file names have to be different.");
  if (!std::ifstream(snapshot).good())
    throw std::runtime_error("PVD: snapshot "+snapshot+" does not exist.");
  std::string dir = directory_of(m_filename);
  std::string relative = snapshot;
  if (!dir.empty() && snapshot.compare(0, dir.size(), dir) == 0)
    relative = snapshot.substr(dir.size());
  else if (!dir.empty() && dir != "./")
    throw std::runtime_error("PVD: snapshot "+snapshot+" is not in the directory of the collection "+m_filename+".");
  // Rewriting a file at the same path replaces the earlier snapshot. Keep only its latest entry.
  for (auto it = m_snapshots.begin(); it != m_snapshots.end(); )
  {
    if (it->second == relative) it = m_snapshots.erase(it);
    else ++it;
  }
  std::map<double, std::string> old = m_snapshots;
  m_snapshots[time] = relative;
  try
  {
    this->write();
  }
  catch (...)
  {
    m_snapshots = old;
    throw;
  }
}

void PvdWriter::write() const
{
  std::ostringstream xml;
  xml.imbue(std::locale::classic());
  xml << std::setprecision(std::numeric_limits<double>::max_digits10)
      << "<?xml version=\"1.0\"?>\n"
      << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
      << "  <Collection>\n";
  for (const auto& s : m_snapshots)
    xml << "    <DataSet timestep=\"" << s.first << "\" group=\"\" part=\"0\" file=\"" << xml_escape(s.second) << "\"/>\n";
  xml << "  </Collection>\n</VTKFile>\n";

  // Write to a temporary file and replace the collection, so a complete file is always on disk
  std::string tmp = m_filename + ".tmp";
  {
    std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
    if (!out)
      throw std::runtime_error("PVD: cannot open temporary file "+tmp+".");
    out << xml.str();
    out.close();
    if (!out)
    {
      std::remove(tmp.c_str());
      throw std::runtime_error("PVD: failed writing temporary file "+tmp+".");
    }
  }
  if (std::rename(tmp.c_str(), m_filename.c_str()) != 0)
  {
    std::remove(tmp.c_str());
    throw std::runtime_error("PVD: cannot replace collection file "+m_filename+".");
  }
}

}  // namespace samos
