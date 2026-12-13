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
 * \file periodic_delaunay.cpp
 * \brief Delaunay triangulation of points in a periodic (toroidal) rectangular box.
 */

#include "periodic_delaunay.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_traits_2.h>
#include <CGAL/Periodic_2_triangulation_vertex_base_2.h>
#include <CGAL/Periodic_2_triangulation_face_base_2.h>

namespace samos
{

namespace
{
  typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

  // Periodic CGAL triangulation (square domains)
  typedef CGAL::Periodic_2_Delaunay_triangulation_traits_2<K>                PGT;
  typedef CGAL::Periodic_2_triangulation_vertex_base_2<PGT>                  PVb0;
  typedef CGAL::Triangulation_vertex_base_with_info_2<int, PGT, PVb0>        PVb;
  typedef CGAL::Periodic_2_triangulation_face_base_2<PGT>                    PFb;
  typedef CGAL::Triangulation_data_structure_2<PVb, PFb>                     PTds;
  typedef CGAL::Periodic_2_Delaunay_triangulation_2<PGT, PTds>               PDT;

  // Euclidean triangulation of points and their periodic images
  struct ImageInfo
  {
    int index;   // index of the original point
    int ox, oy;  // periodic image offset (in units of box size)
  };
  typedef CGAL::Triangulation_vertex_base_with_info_2<ImageInfo, K>          IVb;
  typedef CGAL::Triangulation_data_structure_2<IVb>                          ITds;
  typedef CGAL::Delaunay_triangulation_2<K, ITds>                            IDT;

  //! Map coordinate into the half-open interval [lo, lo + L)
  double wrap(double v, double lo, double L)
  {
    double w = v - L*std::floor((v - lo)/L);
    if (w >= lo + L) w -= L;   // guards against round-off
    if (w < lo) w = lo;
    return w;
  }

  //! Accumulates edges, rejecting self-edges and edges that connect the same pair of points through different images
  class EdgeCollector
  {
  public:
    EdgeCollector(double Lx, double Ly) : m_Lx(Lx), m_Ly(Ly) { }

    //! Add edge between points i and j, where j is displaced from i by (dx, dy) (unwrapped)
    void add(int i, int j, double dx, double dy)
    {
      if (i == j)
        throw std::runtime_error("Periodic Delaunay triangulation: a point is connected to its own periodic image. The box is too small compared to the distance between points.");
      if (!(std::abs(dx) < 0.5*m_Lx && std::abs(dy) < 0.5*m_Ly))
        throw std::runtime_error("Periodic Delaunay triangulation: an edge is longer than half of the box. The box is too small compared to the distance between points.");
      std::pair<int,int> key = (i < j) ? std::make_pair(i, j) : std::make_pair(j, i);
      double sx = (i < j) ? dx : -dx, sy = (i < j) ? dy : -dy;
      auto it = m_edges.find(key);
      if (it == m_edges.end())
        m_edges[key] = std::make_pair(sx, sy);
      else if (std::abs(it->second.first - sx) > 0.25*m_Lx || std::abs(it->second.second - sy) > 0.25*m_Ly)
        throw std::runtime_error("Periodic Delaunay triangulation: two points are connected through two different periodic images. The box is too small compared to the distance between points.");
    }

    std::vector<std::pair<int,int> > edges() const
    {
      std::vector<std::pair<int,int> > result;
      result.reserve(m_edges.size());
      for (const auto& e : m_edges)
        result.push_back(e.first);
      return result;
    }

  private:
    double m_Lx, m_Ly;
    std::map<std::pair<int,int>, std::pair<double,double> > m_edges;
  };

  std::vector<std::pair<int,int> > edges_cgal(const std::vector<double>& x, const std::vector<double>& y,
                                              double xlo, double xhi, double ylo, double yhi)
  {
    double Lx = xhi - xlo, Ly = yhi - ylo;
    if (Lx != Ly)
      throw std::runtime_error("Periodic Delaunay triangulation: CGAL periodic triangulation requires a square box. Use the \"images\" (or \"auto\") method for rectangular boxes.");
    PDT T(PGT::Iso_rectangle_2(xlo, ylo, xhi, yhi));
    PDT::Vertex_handle hint;
    for (std::size_t i = 0; i < x.size(); i++)
    {
      std::size_t nv = T.number_of_vertices();
      PDT::Point p(wrap(x[i], xlo, Lx), wrap(y[i], ylo, Ly));
      PDT::Vertex_handle vh = (hint == PDT::Vertex_handle()) ? T.insert(p) : T.insert(p, hint->face());
      if (T.number_of_vertices() == nv)
        throw std::runtime_error("Periodic Delaunay triangulation: two points coincide.");
      vh->info() = static_cast<int>(i);
      hint = vh;
    }
    if (!T.is_1_cover())
      throw std::runtime_error("Periodic Delaunay triangulation: the triangulation cannot be represented in a single copy of the box (too few points for the box size).");
    EdgeCollector collector(Lx, Ly);
    for (PDT::Edge_iterator eit = T.edges_begin(); eit != T.edges_end(); ++eit)
    {
      PDT::Face_handle f = eit->first;
      int k = eit->second;
      PDT::Vertex_handle va = f->vertex(PDT::cw(k));
      PDT::Vertex_handle vb = f->vertex(PDT::ccw(k));
      PDT::Segment s = T.segment(*eit);
      collector.add(va->info(), vb->info(), s.target().x() - s.source().x(), s.target().y() - s.source().y());
    }
    return collector.edges();
  }

  std::vector<std::pair<int,int> > edges_images(const std::vector<double>& x, const std::vector<double>& y,
                                                double xlo, double xhi, double ylo, double yhi)
  {
    double Lx = xhi - xlo, Ly = yhi - ylo;
    std::size_t N = x.size();
    std::vector<double> xw(N), yw(N);
    for (std::size_t i = 0; i < N; i++)
    {
      xw[i] = wrap(x[i], xlo, Lx);
      yw[i] = wrap(y[i], ylo, Ly);
    }
    // Initial margin: a few typical interparticle distances
    double margin = std::min(3.0*std::sqrt(Lx*Ly/static_cast<double>(N)), std::max(Lx, Ly));
    while (true)
    {
      double wx = std::min(margin, Lx), wy = std::min(margin, Ly);
      std::vector<std::pair<K::Point_2, ImageInfo> > points;
      for (int ox = -1; ox <= 1; ox++)
        for (int oy = -1; oy <= 1; oy++)
          for (std::size_t i = 0; i < N; i++)
          {
            double px = xw[i] + ox*Lx, py = yw[i] + oy*Ly;
            if (px >= xlo - wx && px < xhi + wx && py >= ylo - wy && py < yhi + wy)
              points.push_back(std::make_pair(K::Point_2(px, py), ImageInfo{static_cast<int>(i), ox, oy}));
          }
      IDT T;
      T.insert(points.begin(), points.end());
      if (T.number_of_vertices() != points.size())
        throw std::runtime_error("Periodic Delaunay triangulation: two points coincide.");
      // Every triangle with a vertex in the original box has to have its circumcircle inside the
      // region covered by the images. Then no image can lie inside it and it is a true periodic Delaunay triangle.
      bool valid = true;
      for (IDT::Finite_faces_iterator fit = T.finite_faces_begin(); fit != T.finite_faces_end() && valid; ++fit)
      {
        bool primary = false;
        for (int k = 0; k < 3; k++)
          primary = primary || (fit->vertex(k)->info().ox == 0 && fit->vertex(k)->info().oy == 0);
        if (!primary) continue;
        K::Point_2 c = CGAL::circumcenter(fit->vertex(0)->point(), fit->vertex(1)->point(), fit->vertex(2)->point());
        double R = std::sqrt(CGAL::squared_distance(c, fit->vertex(0)->point()));
        if (c.x() - R < xlo - wx || c.x() + R > xhi + wx || c.y() - R < ylo - wy || c.y() + R > yhi + wy)
          valid = false;
      }
      if (!valid)
      {
        if (wx >= Lx && wy >= Ly)
          throw std::runtime_error("Periodic Delaunay triangulation: unable to construct the triangulation (too few points for the box size).");
        margin *= 2.0;
        continue;
      }
      EdgeCollector collector(Lx, Ly);
      for (IDT::Finite_edges_iterator eit = T.finite_edges_begin(); eit != T.finite_edges_end(); ++eit)
      {
        IDT::Face_handle f = eit->first;
        int k = eit->second;
        IDT::Vertex_handle va = f->vertex(IDT::cw(k));
        IDT::Vertex_handle vb = f->vertex(IDT::ccw(k));
        const ImageInfo& ia = va->info();
        const ImageInfo& ib = vb->info();
        if (!((ia.ox == 0 && ia.oy == 0) || (ib.ox == 0 && ib.oy == 0))) continue;
        collector.add(ia.index, ib.index, vb->point().x() - va->point().x(), vb->point().y() - va->point().y());
      }
      return collector.edges();
    }
  }
}

PeriodicDelaunayMethod periodic_delaunay_method(const std::string& name)
{
  if (name == "auto") return PeriodicDelaunayMethod::Auto;
  if (name == "cgal") return PeriodicDelaunayMethod::CGAL;
  if (name == "images") return PeriodicDelaunayMethod::Images;
  throw std::runtime_error("Unknown periodic triangulation method \""+name+"\". Use \"auto\", \"cgal\" or \"images\".");
}

std::vector<std::pair<int,int> > periodic_delaunay_edges(const std::vector<double>& x, const std::vector<double>& y,
                                                         double xlo, double xhi, double ylo, double yhi,
                                                         PeriodicDelaunayMethod method)
{
  if (x.size() != y.size())
    throw std::runtime_error("Periodic Delaunay triangulation: x and y have different sizes.");
  if (!(xhi > xlo && yhi > ylo))
    throw std::runtime_error("Periodic Delaunay triangulation: box has zero size.");
  if (x.size() < 3)
    throw std::runtime_error("Periodic Delaunay triangulation needs at least three points.");
  if (method == PeriodicDelaunayMethod::Auto)
  {
    if ((xhi - xlo) != (yhi - ylo))
      return edges_images(x, y, xlo, xhi, ylo, yhi);
    // CGAL requires a 1-sheeted covering, which is more restrictive (edges shorter than ~0.41 L) 
    // than what is needed here (edges shorter than L/2). Fall back to images if it cannot be built.
    try
    {
      return edges_cgal(x, y, xlo, xhi, ylo, yhi);
    }
    catch (std::runtime_error&)
    {
      return edges_images(x, y, xlo, xhi, ylo, yhi);
    }
  }
  if (method == PeriodicDelaunayMethod::CGAL)
    return edges_cgal(x, y, xlo, xhi, ylo, yhi);
  return edges_images(x, y, xlo, xhi, ylo, yhi);
}

}
