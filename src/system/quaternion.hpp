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
 * \file quaternion.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Unit quaternions describing the orientation of rigid (e.g., ellipsoidal) particles.
 *
 * Conventions (the same as in LAMMPS):
 *  - q = (q0, q1, q2, q3) = (cos(theta/2), sin(theta/2) u) rotates the body frame by angle theta about
 *    the unit vector u (right-hand rule); the scalar part comes first;
 *  - the identity quaternion (1, 0, 0, 0) aligns body axes x, y, z with the box axes x, y, z;
 *  - rotation_matrix(q) maps body-frame vectors to the lab (box) frame: its columns are the body axes
 *    in the lab frame.
 */

#ifndef __QUATERNION_HPP__
#define __QUATERNION_HPP__

#include <cmath>

namespace samos
{

struct Quaternion
{
  double w = 1.0, x = 0.0, y = 0.0, z = 0.0;

  Quaternion() = default;
  Quaternion(double w_, double x_, double y_, double z_) : w(w_), x(x_), y(y_), z(z_) { }

  double norm() const { return std::sqrt(w*w + x*x + y*y + z*z); }

  //! \return unit quaternion parallel to this one (the identity if this one is zero)
  Quaternion normalised() const
  {
    double n = this->norm();
    if (n == 0.0) return Quaternion();
    return Quaternion(w/n, x/n, y/n, z/n);
  }

  Quaternion conjugate() const { return Quaternion(w, -x, -y, -z); }

  //! Hamilton product (this*q): rotation q followed by rotation this (for vectors in the lab frame)
  Quaternion operator*(const Quaternion& q) const
  {
    return Quaternion(w*q.w - x*q.x - y*q.y - z*q.z,
                      w*q.x + x*q.w + y*q.z - z*q.y,
                      w*q.y - x*q.z + y*q.w + z*q.x,
                      w*q.z + x*q.y - y*q.x + z*q.w);
  }

  //! Rotation matrix that maps body-frame vectors into the lab frame (columns are the body axes)
  void rotation_matrix(double R[3][3]) const
  {
    R[0][0] = w*w + x*x - y*y - z*z;  R[0][1] = 2.0*(x*y - w*z);          R[0][2] = 2.0*(x*z + w*y);
    R[1][0] = 2.0*(x*y + w*z);          R[1][1] = w*w - x*x + y*y - z*z;  R[1][2] = 2.0*(y*z - w*x);
    R[2][0] = 2.0*(x*z - w*y);          R[2][1] = 2.0*(y*z + w*x);          R[2][2] = w*w - x*x - y*y + z*z;
  }

  //! Rotate body-frame vector v into the lab frame
  void to_lab(const double v[3], double out[3]) const
  {
    double R[3][3];
    this->rotation_matrix(R);
    for (int i = 0; i < 3; i++)
      out[i] = R[i][0]*v[0] + R[i][1]*v[1] + R[i][2]*v[2];
  }

  //! Rotate lab-frame vector v into the body frame
  void to_body(const double v[3], double out[3]) const
  {
    double R[3][3];
    this->rotation_matrix(R);
    for (int i = 0; i < 3; i++)
      out[i] = R[0][i]*v[0] + R[1][i]*v[1] + R[2][i]*v[2];
  }

  //! Body axis k (0, 1, 2 for x, y, z) in the lab frame
  void axis(int k, double out[3]) const
  {
    double R[3][3];
    this->rotation_matrix(R);
    out[0] = R[0][k];  out[1] = R[1][k];  out[2] = R[2][k];
  }

  /*! Rotation by the rotation vector phi (angle |phi| about phi/|phi|), i.e. the exponential map.
   *  Accurate for all angles (a series is used for small angles).
   */
  static Quaternion from_rotation_vector(double px, double py, double pz)
  {
    double theta_sq = px*px + py*py + pz*pz;
    double theta = std::sqrt(theta_sq);
    double c, s;   // cos(theta/2), sin(theta/2)/theta
    if (theta < 1e-4)
    {
      c = 1.0 - theta_sq/8.0;
      s = 0.5 - theta_sq/48.0;
    }
    else
    {
      c = std::cos(0.5*theta);
      s = std::sin(0.5*theta)/theta;
    }
    return Quaternion(c, s*px, s*py, s*pz);
  }

  /*! Shortest rotation that takes direction a into direction b (both need not be normalised).
   *  For opposite directions the rotation is by pi about an axis perpendicular to a.
   */
  static Quaternion rotation_between(const double a[3], const double b[3])
  {
    double la = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
    double lb = std::sqrt(b[0]*b[0] + b[1]*b[1] + b[2]*b[2]);
    if (la == 0.0 || lb == 0.0) return Quaternion();
    double u[3] = {a[0]/la, a[1]/la, a[2]/la}, v[3] = {b[0]/lb, b[1]/lb, b[2]/lb};
    double d = u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
    if (d < -1.0 + 1e-12)
    {
      // pick the box axis least parallel to u and rotate by pi about u x axis
      double e[3] = {0.0, 0.0, 0.0};
      int k = (std::fabs(u[0]) < std::fabs(u[1])) ? (std::fabs(u[0]) < std::fabs(u[2]) ? 0 : 2) : (std::fabs(u[1]) < std::fabs(u[2]) ? 1 : 2);
      e[k] = 1.0;
      double c[3] = {u[1]*e[2] - u[2]*e[1], u[2]*e[0] - u[0]*e[2], u[0]*e[1] - u[1]*e[0]};
      double lc = std::sqrt(c[0]*c[0] + c[1]*c[1] + c[2]*c[2]);
      return Quaternion(0.0, c[0]/lc, c[1]/lc, c[2]/lc);
    }
    double c[3] = {u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0]};
    return Quaternion(1.0 + d, c[0], c[1], c[2]).normalised();
  }
};

}  // namespace samos

#endif
