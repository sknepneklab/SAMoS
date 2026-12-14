/* ***************************************************************************
 *
 *  Copyright (C) 2013-2016 University of Dundee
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
 * \file pair_gay_berne_potential.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 14-Dec-2026
 * \brief Gay-Berne potential between ellipsoids.
 * 
 * Forces and torques follow from the derivatives of the energy with respect to the separation r 
 * of the particles and their (infinitesimal) rotations phi_k: with kappa = G12^{-1} r and 
 * iota = B12^{-1} r,
 *   dU_r/dr = -u' [rhat + sigma12^3/(2 r^2) (kappa - (kappa.rhat) rhat)],  u' = 24 epsilon/sigma (2 rho^13 - rho^7),
 *   dchi/dr = 4 mu/r^2 (2 r^T B12^{-1} r/r^2)^(mu-1) (iota - (iota.rhat) rhat),
 *   dU_r/dphi_k = -u' sigma12^3/(2 r^2) kappa x (G_k kappa),
 *   dchi/dphi_k = 4 mu/r^2 (2 r^T B12^{-1} r/r^2)^(mu-1) iota x (B_k iota),
 *   deta/dphi_k = -upsilon/2 eta axial(G_k G12^{-1} - G12^{-1} G_k),
 * where axial(M) = (M_yz - M_zy, M_zx - M_xz, M_xy - M_yx). These are the expressions given in the
 * documentation of pair_style gayberne of LAMMPS.
 */

#include "pair_gay_berne_potential.hpp"

namespace
{
  typedef double Mat3[3][3];
  
  //! G = R diag(d) R^T
  void rotate_diagonal(const double R[3][3], const double d[3], Mat3 G)
  {
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        G[i][j] = R[i][0]*d[0]*R[j][0] + R[i][1]*d[1]*R[j][1] + R[i][2]*d[2]*R[j][2];
  }
  
  double det(const Mat3 A)
  {
    return A[0][0]*(A[1][1]*A[2][2] - A[1][2]*A[2][1]) - A[0][1]*(A[1][0]*A[2][2] - A[1][2]*A[2][0]) + A[0][2]*(A[1][0]*A[2][1] - A[1][1]*A[2][0]);
  }
  
  //! Inverse of a (symmetric positive definite) matrix. \return determinant
  double invert(const Mat3 A, Mat3 inv)
  {
    double d = det(A);
    double id = 1.0/d;
    inv[0][0] =  (A[1][1]*A[2][2] - A[1][2]*A[2][1])*id;
    inv[0][1] = -(A[0][1]*A[2][2] - A[0][2]*A[2][1])*id;
    inv[0][2] =  (A[0][1]*A[1][2] - A[0][2]*A[1][1])*id;
    inv[1][0] = -(A[1][0]*A[2][2] - A[1][2]*A[2][0])*id;
    inv[1][1] =  (A[0][0]*A[2][2] - A[0][2]*A[2][0])*id;
    inv[1][2] = -(A[0][0]*A[1][2] - A[0][2]*A[1][0])*id;
    inv[2][0] =  (A[1][0]*A[2][1] - A[1][1]*A[2][0])*id;
    inv[2][1] = -(A[0][0]*A[2][1] - A[0][1]*A[2][0])*id;
    inv[2][2] =  (A[0][0]*A[1][1] - A[0][1]*A[1][0])*id;
    return d;
  }
  
  void matvec(const Mat3 A, const double v[3], double out[3])
  {
    for (int i = 0; i < 3; i++)
      out[i] = A[i][0]*v[0] + A[i][1]*v[1] + A[i][2]*v[2];
  }
  
  void cross(const double a[3], const double b[3], double out[3])
  {
    out[0] = a[1]*b[2] - a[2]*b[1];
    out[1] = a[2]*b[0] - a[0]*b[2];
    out[2] = a[0]*b[1] - a[1]*b[0];
  }
  
  double dot(const double a[3], const double b[3]) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
  
  //! Shape and energy matrices of a particle in the lab frame
  struct Body
  {
    Mat3 G;        //!< R S^2 R^T
    Mat3 B;        //!< R E R^T
    double s;      //!< (a b + c^2) sqrt(a b)
    bool sphere;   //!< Isotropic shape and well depths
  };
}

void PairGayBernePotential::compute(double dt)
{
  int N = m_system->size();
  bool per_particle = m_system->compute_per_particle_energy();
  
  // Shape and energy matrices of all particles in the lab frame
  vector<Body> body(N);
  for (int i = 0; i < N; i++)
  {
    Particle& p = m_system->get_particle(i);
    double a, b, c, R[3][3];
    p.get_shape(a, b, c);
    p.q.rotation_matrix(R);
    vector<double>& eps = m_well_depths[p.get_type()-1];
    double S2[3] = {a*a, b*b, c*c};
    double E[3] = {pow(eps[0], -1.0/m_mu), pow(eps[1], -1.0/m_mu), pow(eps[2], -1.0/m_mu)};
    rotate_diagonal(R, S2, body[i].G);
    rotate_diagonal(R, E, body[i].B);
    body[i].s = (a*b + c*c)*sqrt(a*b);
    body[i].sphere = (a == b && b == c && eps[0] == eps[1] && eps[1] == eps[2]);
    if (per_particle)
      p.set_pot_energy("gay_berne", 0.0);
  }
  
  m_potential_energy = 0.0;
  for (int i = 0; i < N; i++)
  {
    Particle& pi = m_system->get_particle(i);
    vector<int>& neigh = m_nlist->get_neighbours(i);
    for (unsigned int nj = 0; nj < neigh.size(); nj++)
    {
      int j = neigh[nj];
      Particle& pj = m_system->get_particle(j);
      const GayBerneParameters& par = m_pair_params[pi.get_type()-1][pj.get_type()-1];
      // separation r = r_j - r_i
      double r12[3] = {pj.x - pi.x, pj.y - pi.y, pj.z - pi.z};
      m_system->apply_periodic(r12[0], r12[1], r12[2]);
      double r_sq = dot(r12, r12);
      if (r_sq > par.rcut*par.rcut)
        continue;
      double eps = par.eps, sigma = par.sigma;
      double energy;
      if (body[i].sphere && body[j].sphere)
      {
        // Lennard-Jones
        double s2 = sigma*sigma/r_sq, s6 = s2*s2*s2;
        energy = 4.0*eps*s6*(s6 - 1.0);
        if (m_shifted)
        {
          double c2 = sigma*sigma/(par.rcut*par.rcut), c6 = c2*c2*c2;
          energy -= 4.0*eps*c6*(c6 - 1.0);
        }
        double ff = 48.0*eps*s6*(s6 - 0.5)/r_sq;   // force on j is ff*r12
        pj.fx += ff*r12[0];  pj.fy += ff*r12[1];  pj.fz += ff*r12[2];
        pi.fx -= ff*r12[0];  pi.fy -= ff*r12[1];  pi.fz -= ff*r12[2];
      }
      else
      {
        Mat3 G12, B12, G12_inv, B12_inv;
        for (int a = 0; a < 3; a++)
          for (int b = 0; b < 3; b++)
          {
            G12[a][b] = body[i].G[a][b] + body[j].G[a][b];
            B12[a][b] = body[i].B[a][b] + body[j].B[a][b];
          }
        double det_G12 = invert(G12, G12_inv);
        invert(B12, B12_inv);
        double r = sqrt(r_sq);
        double rhat[3] = {r12[0]/r, r12[1]/r, r12[2]/r};
        double kappa[3], iota[3];
        matvec(G12_inv, r12, kappa);
        matvec(B12_inv, r12, iota);
        double kappa_r = dot(kappa, rhat), iota_r = dot(iota, rhat);
        // distance of closest approach and the radial part
        double sigma12 = 1.0/sqrt(0.5*dot(r12, kappa)/r_sq);
        double h12 = r - sigma12;
        double rho = sigma/(h12 + m_gamma*sigma);
        double rho2 = rho*rho, rho6 = rho2*rho2*rho2;
        double U_r = 4.0*eps*rho6*(rho6 - 1.0);
        double u_prime = 24.0*eps/sigma*rho*rho6*(2.0*rho6 - 1.0);   // -dU_r/dh12
        // orientation dependent strength
        double eta = pow(2.0*body[i].s*body[j].s/det_G12, 0.5*m_upsilon);
        double P2 = 2.0*dot(r12, iota)/r_sq;
        double chi = pow(P2, m_mu);
        double chi_fac = 4.0*m_mu*pow(P2, m_mu - 1.0)/r_sq;
        energy = U_r*eta*chi;
        
        // dU/dr (derivative with respect to the position of particle j)
        double c_s = 0.5*sigma12*sigma12*sigma12/r_sq;
        double dU[3];
        for (int a = 0; a < 3; a++)
        {
          double dUr = -u_prime*(rhat[a] + c_s*(kappa[a] - kappa_r*rhat[a]));
          double dchi = chi_fac*(iota[a] - iota_r*rhat[a]);
          dU[a] = eta*(chi*dUr + U_r*dchi);
        }
        pj.fx -= dU[0];  pj.fy -= dU[1];  pj.fz -= dU[2];
        pi.fx += dU[0];  pi.fy += dU[1];  pi.fz += dU[2];
        
        // torques
        for (int k = 0; k < 2; k++)
        {
          const Body& bk = (k == 0) ? body[i] : body[j];
          Particle& pk = (k == 0) ? pi : pj;
          double Gk[3], Bk[3], dUr[3], dchi[3], deta[3];
          matvec(bk.G, kappa, Gk);
          matvec(bk.B, iota, Bk);
          cross(kappa, Gk, dUr);
          cross(iota, Bk, dchi);
          // M = G_k G12^{-1} - G12^{-1} G_k
          Mat3 M;
          for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
            {
              double m = 0.0;
              for (int c = 0; c < 3; c++)
                m += bk.G[a][c]*G12_inv[c][b] - G12_inv[a][c]*bk.G[c][b];
              M[a][b] = m;
            }
          deta[0] = M[1][2] - M[2][1];  deta[1] = M[2][0] - M[0][2];  deta[2] = M[0][1] - M[1][0];
          double t[3];
          for (int a = 0; a < 3; a++)
          {
            double dUr_phi = -u_prime*c_s*dUr[a];
            double dchi_phi = chi_fac*dchi[a];
            double deta_phi = -0.5*m_upsilon*eta*deta[a];
            t[a] = -(eta*chi*dUr_phi + U_r*chi*deta_phi + U_r*eta*dchi_phi);
          }
          pk.tau_x += t[0];  pk.tau_y += t[1];  pk.tau_z += t[2];
        }
      }
      m_potential_energy += energy;
      if (per_particle)
      {
        pi.add_pot_energy("gay_berne", energy);
        pj.add_pot_energy("gay_berne", energy);
      }
    }
  }
}
