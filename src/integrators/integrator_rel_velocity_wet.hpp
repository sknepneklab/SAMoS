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
 * \file integrator_rel_velocity_wet.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 16-Dec-2026
 * \brief Overdamped dynamics of cell tissues with wet (cell-cell) friction (rel_velocity_wet of AJM).
 */

#ifndef __INTEGRATOR_REL_VELOCITY_WET_H__
#define __INTEGRATOR_REL_VELOCITY_WET_H__

#include <map>
#include <string>
#include <vector>

#include "integrator.hpp"

using std::map;
using std::string;
using std::vector;

/*! Overdamped dynamics with dry (substrate) and wet (cell-cell) friction for tissues described 
 *  by a cell mesh (the active vertex model, AVM). This is the rel_velocity_wet integrator of AJM 
 *  adapted to SAMoS, where the degrees of freedom are the cell centres r_i and the corners of 
 *  the cell polygons (the dual vertices) are functions of them, u_f = sum_i J_fi v_i, with J_fi 
 *  the Jacobian of the face centre (circumcentre or centroid) f with respect to cell centre i.
 *
 *  The friction forces derive from the Rayleigh dissipation function
 *
 *    R = 1/2 sum_rho w_rho |a_rho v|^2,
 *
 *  a sum over rates a_rho v (linear combinations of the velocities) with weights w_rho >= 0:
 *   - dry: v_i for every integrated particle, w = gamma_i;
 *   - cell contact: v_i - v_j for every junction between cells i and j, w = (zeta_cell_i + zeta_cell_j)/2;
 *   - vertex edge: u_g - u_f for every junction (edge f-g of the cell polygons), with w the mean 
 *     of zeta_vertex at its two ends; zeta_vertex at a corner is the mean over the cells it belongs to;
 *   - cell shape: u_f - U_i for every corner f of cell i, with U_i the arithmetic mean of the 
 *     corners of the cell, w = eta_shape_i/n_i (n_i corners).
 *  The velocities of the integrated particles solve the force balance D v = F, with the friction 
 *  matrix D = sum_rho w_rho a_rho^T a_rho (symmetric positive semidefinite, 3x3 blocks), and 
 *  positions are updated as r_i' = r_i + dt v_i.
 *
 *  Cells are the particles with a cell polygon (in the tissue, attached to the mesh; boundary 
 *  cells only with include_boundary, in which case their polygon is closed through the cell 
 *  centre as in the vertex-particle potential). Particles outside the integrated group do not 
 *  move: in the rates their velocity is zero (as fixed vertices in AJM).
 *
 *  Differences from AJM: in AJM the degrees of freedom are the cell vertices and the cell 
 *  velocity is the mean of its vertices; here it is the velocity of the cell centre. In AJM, 
 *  cell contact friction alone leaves the shapes of cells undamped; here it is complete, while 
 *  vertex-edge and shape friction alone are not (motions of cell centres that keep all corners 
 *  in place are not damped by them).
 *
 *  Null modes. Connected components of the cell-contact graph (positive cell contact friction 
 *  between integrated cells) are anchored if one of their particles has positive dry friction, 
 *  is in contact with a particle that does not move, or if vertex-edge and shape rates damp the 
 *  uniform translation of the component in all directions (e.g. through corners shared with 
 *  particles that do not move). The velocity of an unanchored component is defined up to a 
 *  uniform translation. With frame auto (or zero_mean) its mean velocity is 
 *  set to zero (a gauge); frame lab rejects unanchored components. The net force on an 
 *  unanchored component has to vanish (force_balance error, within force_balance_atol + 
 *  force_balance_rtol sum |F|) or is removed uniformly (force_balance frame_reaction: the frame 
 *  provides the reaction). Translations that are only partly damped, rates that couple the 
 *  translations of different unanchored components and particles damped neither by dry friction 
 *  nor by contacts are rejected with an error. 
 *
 *  The linear system is solved with the conjugate gradient method (3x3 block Jacobi 
 *  preconditioner, projected onto the complement of the null modes, starting from the 
 *  velocities of the previous step). The step is rejected (an exception is thrown before the 
 *  positions change) if the solver does not converge, the result is not finite or, with 
 *  positive max_move, a particle would move further than max_move.
 *
 *  Parameters: gamma (0), zeta_cell (1), zeta_vertex (0), eta_shape (0), include_boundary, 
 *  frame (auto, zero_mean or lab), force_balance (error or frame_reaction), force_balance_atol 
 *  (1e-12), force_balance_rtol (1e-10), solver_tolerance (1e-10), solver_max_iter (10000), 
 *  max_move (-1, disabled) and temperature (only 0: there is no thermal noise). Friction 
 *  coefficients of a particle type are set with set_type_parameters.
 */
class IntegratorRelVelocityWet : public Integrator
{
public:
  
  //! Constructor
  IntegratorRelVelocityWet(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist, ConstrainerPtr cons, ValuePtr temp, pairs_type& param);
  
  //! Advance the integrated particles by one time step
  void integrate();
  
  //! Friction coefficients (gamma, zeta_cell, zeta_vertex, eta_shape) of a particle type
  void set_type_parameters(pairs_type& param);
  
  //! Diagnostics of the last step (solver, null modes, dissipated power)
  const map<string, double>& get_diagnostics() const { return m_diagnostics; }
  
  //! Friction forces of a mechanism (dry, cell_contact, vertex_edge, cell_shape or total) on all particles in the last step
  const vector<double>& get_friction_forces(const string& mechanism) const;
  
  //! Friction matrix D of the current configuration (for the integrated particles, 3x3 blocks, row major)
  vector<double> friction_matrix(vector<int>& particles);
  
  //! Velocities solving the force balance for the current forces (without moving the particles)
  vector<double> solve_velocities();
  
  //! Names of the friction mechanisms
  static const vector<string>& mechanisms();
  
  //! Small 3x3 matrix
  struct Block { double m[3][3]; };
  
private:
  
  //! Velocity of a corner of a cell polygon: u = sum_k J_k v_{p_k}
  struct Node
  {
    vector<int> particles;
    vector<Block> jacobian;
    double zeta = 0.0;     //!< zeta_vertex (mean over the cells the corner belongs to)
    int ncells = 0;
  };
  struct Contact { int i, j; double w; };
  struct EdgeRate { int f, g; double w; };
  struct Cell { int particle; vector<int> nodes; double w; };
  
  // Parameters
  map<string, double> m_coef;                     //!< Global friction coefficients
  map<int, map<string, double> > m_type_coef;     //!< Friction coefficients of particle types
  bool m_include_boundary;
  string m_frame;
  string m_force_balance;
  double m_balance_atol, m_balance_rtol;
  double m_tol;
  int m_max_iter;
  double m_max_move;
  
  // Rates of the current configuration
  int m_N;                                //!< Number of particles
  vector<int> m_free;                     //!< Integrated particles
  vector<int> m_slot;                     //!< Index of a particle among the integrated ones (-1 if it does not move)
  vector<double> m_gamma;                 //!< Dry friction of every particle (0 for those that do not move)
  vector<Node> m_nodes;
  vector<Contact> m_contacts;
  vector<EdgeRate> m_edges;
  vector<Cell> m_cells;
  vector<vector<int> > m_gauges;          //!< Unanchored components (integrated particles)
  vector<Block> m_precond;                //!< Inverse diagonal blocks of D
  
  map<string, double> m_diagnostics;
  map<string, vector<double> > m_forces;  //!< Friction forces of each mechanism (3 per particle)
  
  double coefficient(int type, const string& key) const;
  void read_coefficient(pairs_type& param, const string& key, map<string, double>& target, const string& prefix);
  void assemble();
  void certify();
  void precondition();
  //! y = D x (x and y have 3 entries per particle); optionally stores the force of each mechanism
  void apply(const vector<double>& x, vector<double>& y, map<string, vector<double> >* split = nullptr, map<string, double>* power = nullptr) const;
  //! Solve D v = b for the integrated particles (3 entries per integrated particle)
  vector<double> solve(vector<double> b, const vector<double>& guess);
  void project(vector<double>& x) const;
  vector<double> forces() const;
};

typedef shared_ptr<IntegratorRelVelocityWet> IntegratorRelVelocityWetPtr;

#endif
