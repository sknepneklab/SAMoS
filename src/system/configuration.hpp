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
 * \file configuration.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief Initial configurations stored in a single JSON document.
 *
 * A configuration contains everything needed to set up a System: the simulation
 * box, particles, bonds, angles and the connectivity of the boundary of tissues.
 * It replaces the separate particle, bond, angle and boundary files of the legacy
 * input format (which is still supported). The document has the form
 *
 * \code{.json}
 * {
 *   "format": "samos",
 *   "schema_version": 1,
 *   "box": {"lengths": [100.0, 100.0, 10.0], "periodic": true},
 *   "num_types": {"particles": 2, "bonds": 1, "angles": 1},
 *   "particles": [
 *     {"id": 0, "type": 1, "r": [0.0, 0.0, 0.0], "radius": 1.0, "n": [1.0, 0.0, 0.0]},
 *     ...
 *   ],
 *   "bonds": [{"id": 0, "type": 1, "particles": [0, 1]}, ...],
 *   "angles": [{"id": 0, "type": 1, "particles": [0, 1, 2]}, ...],
 *   "boundary_neighbours": [[0, 1], [1, 2], ...],
 *   "metadata": {"description": "..."}
 * }
 * \endcode
 *
 * Only "format", "schema_version", "box" and "particles" are required. Particle records
 * require "id" and "r"; all other fields are optional:
 *
 *   key           | meaning                                              | default
 *   --------------|------------------------------------------------------|----------------
 *   id            | particle index (ids have to be 0, 1, ..., N-1)       | required
 *   r             | position [x, y, z]                                   | required
 *   type          | particle type (positive integer)                     | 1
 *   radius        | particle radius                                      | 1
 *   v             | velocity [vx, vy, vz]                                | [0, 0, 0]
 *   n             | director (orientation) [nx, ny, nz]                  | [1, 0, 0]
 *   normal        | normal to the surface [Nx, Ny, Nz] (tissue meshes)   | [0, 0, 0]
 *   omega         | angular velocity                                     | 0
 *   length        | rod length                                           | 1
 *   image         | periodic image flags [ix, iy, iz]                    | [0, 0, 0]
 *   parent        | parent particle (cell division), -1 for none         | -1
 *   mass          | mass                                                 | 1
 *   molecule      | molecule (ids 0, 1, ..., M-1; all or no particles)   | one per particle
 *   A0            | native area of a cell                                | pi radius^2
 *   default_A0    | native area of a newly created cell of this type     | A0
 *   age           | age (populations)                                    | 0
 *   boundary      | true for particles at the boundary of a tissue       | false
 *   in_tissue     | true for particles that belong to a tissue           | true if "boundary" is given
 *
 * If any particle has the "boundary" or "in_tissue" field, the system is a tissue and
 * groups "tissue", "environment", "boundary" and "internal" are created.
 *
 * Bond and angle records have "id" (0, 1, ..., M-1), "type" (default 1), "particles"
 * and "exclude" (default true). If "exclude" is true, the bonded particles are excluded
 * from pairwise (non-bonded) interactions.
 *
 * The number of particle (bond, angle) types is the largest type present, unless it is
 * set explicitly with "num_types" (useful if new types appear during a simulation).
 * "metadata" is an arbitrary object that is not interpreted.
 *
 * The reader is strict: unknown and duplicate keys, wrong types and non-finite numbers are
 * errors, and the error message gives the location of the problem in the document.
 */

#ifndef __CONFIGURATION_HPP__
#define __CONFIGURATION_HPP__

#include <string>
#include <utility>
#include <vector>

#include "particle.hpp"
#include "bond.hpp"
#include "angle.hpp"

class System;

namespace samos
{

//! Format identifier of SAMoS JSON configurations
const std::string CONFIGURATION_FORMAT = "samos";

//! Current version of the configuration schema
const int CONFIGURATION_SCHEMA_VERSION = 1;

//! Initial configuration of a system (validated content of a JSON configuration)
struct Configuration
{
  double Lx = 0.0, Ly = 0.0, Lz = 0.0;           //!< Box size (the box is centred at the origin)
  bool periodic = false;                          //!< If true, use periodic boundary conditions
  std::vector<Particle> particles;                //!< Particles (index equals particle id)
  std::vector<Bond> bonds;                        //!< Bonds (index equals bond id)
  std::vector<bool> bond_exclude;                 //!< Exclude bonded pairs from non-bonded interactions
  std::vector<Angle> angles;                      //!< Angles (index equals angle id)
  std::vector<bool> angle_exclude;                //!< Exclude particles in an angle from non-bonded interactions
  std::vector<std::pair<int,int> > boundary_neighbours;  //!< Pairs of neighbouring boundary particles (tissues)
  bool has_bonds = false;                         //!< True if the document has a bonds section
  bool has_angles = false;                        //!< True if the document has an angles section
  bool has_boundary_neighbours = false;           //!< True if the document has a boundary_neighbours section
  bool has_molecules = false;                     //!< True if particles have molecule ids
  bool tissue = false;                            //!< True if particles carry tissue flags
  int n_types = 0;                                //!< Number of particle types
  int n_bond_types = 0;                           //!< Number of bond types
  int n_angle_types = 0;                          //!< Number of angle types
  std::string metadata = "{}";                    //!< Metadata (serialised JSON object)
};

//! Read and validate a configuration from a JSON file
Configuration read_configuration(const std::string& filename);

//! Parse and validate a configuration from a JSON string
//! \param text JSON document
//! \param source Name of the source (used in error messages)
Configuration parse_configuration(const std::string& text, const std::string& source = "configuration");

//! Serialise the current state of a system as a JSON configuration
//! \param sys System
//! \param metadata JSON object (serialised) stored as metadata
std::string configuration_json(System& sys, const std::string& metadata = "{}");

//! Write the current state of a system into a JSON configuration file
void write_configuration(System& sys, const std::string& filename, const std::string& metadata = "{}");

}  // namespace samos

#endif
