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
 * \file periodic_delaunay.hpp
 * \brief Delaunay triangulation of points in a periodic (toroidal) rectangular box.
 */

#ifndef __PERIODIC_DELAUNAY_HPP__
#define __PERIODIC_DELAUNAY_HPP__

#include <string>
#include <utility>
#include <vector>

namespace samos
{

//! Algorithm used to build the periodic Delaunay triangulation
enum class PeriodicDelaunayMethod
{
  Auto,     //!< CGAL periodic triangulation for square boxes, periodic images otherwise
  CGAL,     //!< CGAL::Periodic_2_Delaunay_triangulation_2 (square boxes only)
  Images    //!< Delaunay triangulation of the points and their periodic images (any rectangular box)
};

//! Convert method name ("auto", "cgal" or "images") into a PeriodicDelaunayMethod
PeriodicDelaunayMethod periodic_delaunay_method(const std::string& name);

/*! Compute the edges of the Delaunay triangulation of points on a flat torus.
 *  
 *  The torus is the rectangle [xlo, xhi) x [ylo, yhi) with opposite sides identified.
 *  Every edge is returned once as a pair (i, j) with i < j, where i and j index the input points. 
 *  The triangulation has to be a simplicial complex in which every edge is shorter than half 
 *  of the box in each direction (so that the minimum image convention identifies edges uniquely).
 *  If this is not the case (e.g., too few points for the box size), or if two points coincide,
 *  std::runtime_error is thrown.
 *
 *  The CGAL method uses CGAL::Periodic_2_Delaunay_triangulation_2, which requires a square box.
 *  The Images method triangulates the points together with their periodic images within a margin 
 *  around the box with CGAL::Delaunay_triangulation_2 and accepts only triangles whose circumcircles 
 *  lie within the region covered by the images (the margin is increased until this holds), 
 *  which guarantees that the result is the periodic Delaunay triangulation.
 *
 *  \param x x coordinates of the points
 *  \param y y coordinates of the points
 *  \param xlo lower x boundary of the box
 *  \param xhi upper x boundary of the box
 *  \param ylo lower y boundary of the box
 *  \param yhi upper y boundary of the box
 *  \param method algorithm to use
 *  \return list of edges
 */
std::vector<std::pair<int,int> > periodic_delaunay_edges(const std::vector<double>& x, const std::vector<double>& y,
                                                         double xlo, double xhi, double ylo, double yhi,
                                                         PeriodicDelaunayMethod method = PeriodicDelaunayMethod::Auto);

}

#endif
