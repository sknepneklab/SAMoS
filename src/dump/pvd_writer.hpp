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
 * \file pvd_writer.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief ParaView data (PVD) collection that lists VTP snapshots with their simulation times.
 *
 * Opening the PVD file in ParaView loads the whole time series with the correct
 * physical time of each snapshot. The collection is rewritten after each new snapshot,
 * by writing a temporary file which then replaces the old collection, so the file on
 * disk is always complete, even if the simulation is interrupted.
 */

#ifndef __PVD_WRITER_HPP__
#define __PVD_WRITER_HPP__

#include <map>
#include <string>

namespace samos
{

class PvdWriter
{
public:

  //! Construct a collection
  //! \param filename Name of the PVD file (has to end in .pvd)
  explicit PvdWriter(const std::string& filename);

  //! Add a snapshot and rewrite the collection
  //! \param snapshot Name of an existing VTP file
  //! \param time Simulation time of the snapshot
  //! \note A snapshot recorded at the same time as an earlier one replaces it.
  void record(const std::string& snapshot, double time);

  //! \return name of the collection file
  const std::string& filename() const { return m_filename; }

  //! \return number of snapshots in the collection
  std::size_t size() const { return m_snapshots.size(); }

private:

  std::string m_filename;                    //!< Name of the PVD file
  std::map<double, std::string> m_snapshots; //!< Snapshots (relative to the PVD file) ordered by time

  //! Write the collection
  void write() const;
};

}  // namespace samos

#endif
