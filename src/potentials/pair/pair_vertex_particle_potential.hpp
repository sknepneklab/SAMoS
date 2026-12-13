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
 * \file pair_vertex_particle_potential.hpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 19-Nov-2015
 * \brief Declaration of PairVertexParticlePotential class
 *
 * Implements the Active Vertex Model (AVM) of 
 * D. L. Barton, S. Henkes, C. J. Weijer and R. Sknepnek, PLoS Comput. Biol. 13, e1005569 (2017).
 */ 

#ifndef __PAIR_VERTEX_PARTICLE_POTENTIAL_HPP__
#define __PAIR_VERTEX_PARTICLE_POTENTIAL_HPP__

#include <cmath>
#include <vector>

#include "pair_potential.hpp"

using std::make_pair;
using std::sqrt;
using std::vector;

//! Type-specific parameters of the vertex-particle (AVM) potential
struct VertexParticleParameters
{
  double K;        //!< area modulus
  double gamma;    //!< perimeter modulus
  double lambda;   //!< junction tension
};

/*! PairVertexParticlePotential implements the vertex model energy of the
 *  Active Vertex Model. Particles are cell centres. Cells are dual polygons 
 *  of the (Delaunay) triangulation of the cell centres, whose corners are the 
 *  centres (circumcentres) of the triangles. The energy is
 *  \f[
 *     E = \sum_i \left[\frac{K_i}{2}\left(A_i - A_i^0\right)^2 + \frac{\Gamma_i}{2}P_i^2 
 *         + \sum_{\mu\in i}\Lambda_{\mu,\mu+1}\,l_{\mu,\mu+1}\right],
 *  \f]
 *  where the sum runs over all cells (non-boundary tissue particles unless 
 *  include_boundary is set), \f$A_i\f$ and \f$P_i\f$ are cell area and perimeter, and 
 *  the last term sums over the cell's junctions. Each junction is shared by two cells, so it 
 *  contributes twice. With a uniform \f$\Lambda\f$ the energy equals 
 *  \f$\sum_i [K/2 (A_i-A_0)^2 + \Gamma/2 (P_i - P_0)^2]\f$ + const with \f$P_0 = -\Lambda/\Gamma\f$.
 *
 *  The force on cell centre \f$k\f$ is \f$\mathbf{F}_k = -\nabla_k E\f$. Since each corner
 *  \f$\mathbf{r}_\mu\f$ depends only on the three centres of its triangle, 
 *  \f$\mathbf{F}_k = -\sum_i\sum_{\mu\in i, k\in\mu} (\partial E_i/\partial\mathbf{r}_\mu)\cdot
 *  (\partial\mathbf{r}_\mu/\partial\mathbf{r}_k)\f$. The force is computed by "scattering" 
 *  the gradient of each cell's energy with respect to its corners onto the three particles 
 *  that define each corner.
 *
 *  If compute_stress is set, the cell stress
 *  \f$\sigma_i = \frac{1}{A_i}\sum_{\mu\in i}\frac{\partial E_i}{\partial\mathbf{r}_\mu}\otimes(\mathbf{r}_\mu-\mathbf{r}_i)\f$
 *  (positive = tensile) is added to the particle's stress tensor. For the energy above, 
 *  \f$\sigma_i = K_i(A_i-A_i^0)\,\mathbb{I} + \frac{1}{A_i}\sum_{e\in i} T_e\, l_e\,\hat{\mathbf{t}}_e\otimes\hat{\mathbf{t}}_e\f$,
 *  with junction tension \f$T_e = \Gamma_i P_i + \Lambda_e\f$.
 */
class PairVertexParticlePotential : public PairPotential
{
public:
  
  //! Constructor
  //! \param sys Pointer to the System object
  //! \param msg Pointer to the internal state messenger
  //! \param nlist Pointer to the global neighbour list
  //! \param val Value control object (for phasing in)
  //! \param param Contains information about all parameters (K, gamma, lambda, ...)
  PairVertexParticlePotential(SystemPtr sys, MessengerPtr msg, NeighbourListPtr nlist, ValuePtr val, pairs_type& param);
  
  //! Set type parameters (K, gamma and lambda) for cells of a given type
  void set_type_parameters(pairs_type& pair_param);
                                                                                                                
  //! Set junction tension (lambda) between cells of two given types
  void set_pair_parameters(pairs_type& pair_param);
  
  //! Returns true since vertex-particle potential needs neighbour list
  bool need_nlist() { return true; }
  
  //! Computes potentials and forces for all particles
  void compute(double);
  
private:
       
  double m_K;                       //!< cell area stiffness
  double m_gamma;                   //!< cell perimeter stiffness
  double m_lambda;                  //!< cell contact stiffness
  bool m_has_part_params;           //!< true if type specific particle parameters are given
  int m_mesh_update_steps;          //!< number of time steps between mesh (tessalation) recalculation
  bool m_include_boundary;          //!< if true, include energies of boundary cells
  vector<VertexParticleParameters> m_particle_params;   //!< type specific particle parameters 
  vector<vector<double> > m_pair_lambda;                //!< type specific junction tensions
  
  // Work arrays (kept to avoid reallocation at every step)
  vector<Vector3d> m_corners;        //!< corners of the current cell polygon
  vector<Vector3d> m_grad;           //!< gradient of the current cell's energy with respect to its corners
  vector<int> m_across;              //!< neighbour across each edge of the current cell polygon (-1 if none)
  vector<int> m_source;              //!< face that defines each corner (-1 if the corner is the cell centre itself)

  //! Parameters of a cell of a given type
  const VertexParticleParameters& cell_params(int type) const
  {
    return m_has_part_params ? m_particle_params[type-1] : m_global_params;
  }
  
  //! Tension of the junction of a cell of type ti with a neighbour of type tj (tj < 0 if there is no neighbour)
  double junction_tension(int ti, int tj) const
  {
    if (m_has_pair_params && tj > 0)
      return m_pair_lambda[ti-1][tj-1];
    return this->cell_params(ti).lambda;
  }
  
  //! Check that type is in the valid range
  int checked_type(const string& value, const string& what) const;
  
  VertexParticleParameters m_global_params;   //!< global parameters
};

typedef shared_ptr<PairVertexParticlePotential> PairVertexParticlePotentialPtr;

#endif
