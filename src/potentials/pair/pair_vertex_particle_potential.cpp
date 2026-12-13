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
 * \file pair_vertex_particle_potential.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 31-Oct-2013
 * \brief Implementation of PairVertexParticlePotential class
 */ 

#include "pair_vertex_particle_potential.hpp"

PairVertexParticlePotential::PairVertexParticlePotential(SystemPtr sys, MessengerPtr msg, NeighbourListPtr nlist, ValuePtr val, pairs_type& param) 
  : PairPotential(sys, msg, nlist, val, param), 
    m_has_part_params(false), 
    m_mesh_update_steps(0),
    m_include_boundary(false)
{
  m_known_params.push_back("K");
  m_known_params.push_back("gamma");
  m_known_params.push_back("lambda");
  m_known_params.push_back("phase_in");
  m_known_params.push_back("compute_stress");
  m_known_params.push_back("mesh_update_steps");
  m_known_params.push_back("include_boundary");
  string param_test = this->params_ok(param);
  if (param_test != "")
  {
    m_msg->msg(Messenger::ERROR,"Parameter \""+param_test+"\" is not a valid parameter for vertex-particle pair potential.");
    throw runtime_error("Unknown parameter \""+param_test+"\" in vertex-particle model.");
  }

  auto read = [&](const string& key, const string& what, double& value)
  {
    if (param.find(key) == param.end())
    {
      m_msg->msg(Messenger::WARNING,"No "+what+" ("+key+") specified for vertex-particle pair potential. Setting it to 1.");
      value = 1.0;
    }
    else
    {
      value = lexical_cast<double>(param[key]);
      m_msg->msg(Messenger::INFO,"Global "+what+" ("+key+") for vertex-particle pair potential is set to "+param[key]+".");
    }
    m_msg->write_config("potential.pair.vertex_particle."+key,lexical_cast<string>(value));
  };
  read("K", "area stiffness", m_K);
  read("gamma", "perimeter stiffness", m_gamma);
  read("lambda", "junction tension", m_lambda);
  m_global_params.K = m_K;
  m_global_params.gamma = m_gamma;
  m_global_params.lambda = m_lambda;
  
  if (param.find("phase_in") != param.end())
  {
    m_msg->msg(Messenger::INFO,"VertexParticle pair potential. Gradually phasing in the potential for new particles.");
    m_phase_in = true;
    m_msg->write_config("potential.pair.vertex_particle.phase_in","true");
  }    
  
  if (param.find("compute_stress") != param.end())
  {
    m_msg->msg(Messenger::INFO,"VertexParticle pair potential. Compute per cell stress tensor.");
    m_compute_stress = true;
    m_msg->write_config("potential.pair.vertex_particle.compute_stress","true");
  }
  
  if (param.find("mesh_update_steps") == param.end())
  {
    m_msg->msg(Messenger::INFO,"Number of time steps between mesh rebuilds in vertex-particle pair potential not set. The mesh is only rebuilt with the neighbour list; otherwise it is kept Delaunay by equiangulation (T1 transitions).");
    m_mesh_update_steps = 0;
  }
  else
  {
    m_mesh_update_steps = lexical_cast<int>(param["mesh_update_steps"]);
    if (m_mesh_update_steps < 0)
      throw runtime_error("Vertex-particle potential: mesh_update_steps has to be non-negative.");
    m_msg->msg(Messenger::INFO,"Number of time steps between mesh rebuilds in vertex-particle pair potential set to "+param["mesh_update_steps"]+".");
  }
  m_msg->write_config("potential.pair.vertex_particle.mesh_update_steps",lexical_cast<string>(m_mesh_update_steps));
  
  if (param.find("include_boundary") != param.end())
  {
    m_msg->msg(Messenger::INFO,"Vertex-particle pair potential includes energies of boundary cells (closed through the boundary particle).");
    m_include_boundary = true;
  }
  else
    m_msg->msg(Messenger::INFO,"Vertex-particle pair potential does not include energies of boundary cells.");
  m_msg->write_config("potential.pair.vertex_particle.include_boundary", m_include_boundary ? "true" : "false");
  
  m_particle_params.assign(m_ntypes, m_global_params);
  m_pair_lambda.assign(m_ntypes, vector<double>(m_ntypes, m_lambda));
}

int PairVertexParticlePotential::checked_type(const string& value, const string& what) const
{
  int type = lexical_cast<int>(value);
  if (type < 1 || type > m_ntypes)
  {
    m_msg->msg(Messenger::ERROR,"Vertex-particle potential: "+what+" "+value+" is out of range [1,"+lexical_cast<string>(m_ntypes)+"].");
    throw runtime_error("Vertex-particle potential: particle type "+value+" out of range. Use the ntypes parameter to set the number of types.");
  }
  return type;
}

void PairVertexParticlePotential::set_type_parameters(pairs_type& pair_param)
{
  if (pair_param.find("type") == pair_param.end())
  {
    m_msg->msg(Messenger::ERROR,"type has not been defined for type specific parameters in vertex-particle potential.");
    throw runtime_error("Missing key for pair potential parameters.");
  }
  int type = this->checked_type(pair_param["type"], "type");
  
  // Type parameters default to the current value for that type
  VertexParticleParameters& p = m_particle_params[type-1];
  auto read = [&](const string& key, const string& what, double& value)
  {
    if (pair_param.find(key) != pair_param.end())
    {
      value = lexical_cast<double>(pair_param[key]);
      m_msg->msg(Messenger::INFO,"VertexParticle pair potential. Setting "+what+" to "+pair_param[key]+" for particles of type "+pair_param["type"]+".");
    }
    m_msg->write_config("potential.pair.vertex_particle.type_"+pair_param["type"]+"."+key,lexical_cast<string>(value));
  };
  read("K", "area stiffness", p.K);
  read("gamma", "perimeter stiffness", p.gamma);
  read("lambda", "junction tension", p.lambda);
  m_has_part_params = true;
}
                                                                                                              
void PairVertexParticlePotential::set_pair_parameters(pairs_type& pair_param)
{
  if (pair_param.find("type_1") == pair_param.end())
  {
    m_msg->msg(Messenger::ERROR,"type_1 has not been defined for pair potential parameters in vertex-particle potential.");
    throw runtime_error("Missing key for pair potential parameters.");
  }
  if (pair_param.find("type_2") == pair_param.end())
  {
    m_msg->msg(Messenger::ERROR,"type_2 has not been defined for pair potential parameters in vertex-particle potential.");
    throw runtime_error("Missing key for pair potential parameters.");
  }
  if (pair_param.find("lambda") == pair_param.end())
  {
    m_msg->msg(Messenger::ERROR,"Junction tension (lambda) has to be given for pair parameters in vertex-particle potential.");
    throw runtime_error("Missing lambda for vertex-particle pair parameters.");
  }
  int type_1 = this->checked_type(pair_param["type_1"], "type_1");
  int type_2 = this->checked_type(pair_param["type_2"], "type_2");
  double lambda = lexical_cast<double>(pair_param["lambda"]);
  m_msg->msg(Messenger::INFO,"VertexParticle pair potential. Setting junction tension to "+pair_param["lambda"]+" between cells of types "+pair_param["type_1"]+" and "+pair_param["type_2"]+".");
  m_msg->write_config("potential.pair.vertex_particle.type_"+pair_param["type_1"]+"_and_type_"+pair_param["type_2"]+".lambda",lexical_cast<string>(lambda));
  m_pair_lambda[type_1-1][type_2-1] = lambda;
  m_pair_lambda[type_2-1][type_1-1] = lambda;
  m_has_pair_params = true;
}

//! \param dt time step sent by the integrator 
void PairVertexParticlePotential::compute(double dt)
{
  if (m_mesh_update_steps > 0)
    if (m_system->get_step() % m_mesh_update_steps == 0)
      m_nlist->build_mesh();
  
  Mesh& mesh = m_system->get_mesh();
  vector<Face>& faces = mesh.get_faces();
  vector<Vertex>& vertices = mesh.get_vertices();
  
  if (m_system->compute_per_particle_energy())
    for (int i = 0; i < m_system->size(); i++)
      m_system->get_particle(i).set_pot_energy("vp",0.0);
  if (m_system->record_force_type())
    this->reset_force_types("vp");
  
  m_potential_energy = 0.0;
  for (int i = 0; i < mesh.size(); i++)
  {
    Particle& pi = m_system->get_particle(i);
    Vertex& V = vertices[i];
    if (!pi.in_tissue || !V.attached) continue;
    if (V.boundary && !m_include_boundary) continue;
    
    const VertexParticleParameters& par = this->cell_params(V.type);
    double alpha = 1.0;
    if (m_phase_in && dt > 0.0)
      alpha = m_val->get_val(static_cast<int>(pi.age/dt));
    
    // Assemble the cell polygon: its corners, which face (or the cell centre itself) defines each corner,
    // and which neighbour lies across each polygon edge (corner k -> corner k+1).
    m_corners.clear();  m_source.clear();  m_across.clear();
    int n = V.dual.size();
    if (!V.boundary)
    {
      for (int k = 0; k < n; k++)
      {
        m_corners.push_back(mesh.face_centre(V.dual[k], i));
        m_source.push_back(V.dual[k]);
        m_across.push_back(V.dual_neighbour_map[(k + 1) % n]);
      }
    }
    else  // boundary cell is closed through the cell centre; the last face in the dual is the hole
    {
      m_corners.push_back(V.r);
      m_source.push_back(-1);
      m_across.push_back(-1);
      for (int k = 0; k < n - 1; k++)
      {
        m_corners.push_back(mesh.face_centre(V.dual[k], i));
        m_source.push_back(V.dual[k]);
        m_across.push_back((k < n - 2) ? V.dual_neighbour_map[k + 1] : -1);
      }
    }
    int m = m_corners.size();
    if (m < 3) continue;   // a cell polygon needs at least three corners
    
    // Geometry of the cell
    const Vector3d& N = V.N;
    double area = 0.0, perim = 0.0, junction_energy = 0.0;
    for (int k = 0; k < m; k++)
    {
      const Vector3d& a = m_corners[k];
      const Vector3d& b = m_corners[(k + 1) % m];
      area += dot(cross(a - V.r, b - V.r), N);
      double l = (b - a).len();
      perim += l;
      int tj = (m_across[k] >= 0) ? vertices[m_across[k]].type : -1;
      junction_energy += this->junction_tension(V.type, tj)*l;
    }
    area *= 0.5;
    double dA = area - pi.A0;
    double cell_energy = 0.5*par.K*dA*dA + 0.5*par.gamma*perim*perim + junction_energy;
    
    // Gradient of the cell energy with respect to each corner
    m_grad.assign(m, Vector3d(0.0, 0.0, 0.0));
    for (int k = 0; k < m; k++)
    {
      int km = (k == 0) ? m - 1 : k - 1;
      int kp = (k == m - 1) ? 0 : k + 1;
      const Vector3d& r_m = m_corners[km];
      const Vector3d& r   = m_corners[k];
      const Vector3d& r_p = m_corners[kp];
      Vector3d t_m = (r - r_m).unit();      // unit vector along edge (k-1 -> k)
      Vector3d t_p = (r_p - r).unit();      // unit vector along edge (k -> k+1)
      int tj_m = (m_across[km] >= 0) ? vertices[m_across[km]].type : -1;
      int tj_p = (m_across[k] >= 0) ? vertices[m_across[k]].type : -1;
      double lambda_m = this->junction_tension(V.type, tj_m);
      double lambda_p = this->junction_tension(V.type, tj_p);
      m_grad[k] = (0.5*par.K*dA)*cross(r_p - r_m, N) 
                + (par.gamma*perim)*(t_m - t_p) 
                + lambda_m*t_m - lambda_p*t_p;
    }
    
    // Scatter the gradient onto the particles that define each corner
    for (int k = 0; k < m; k++)
    {
      if (m_source[k] < 0)
      {
        Vector3d f = -alpha*m_grad[k];
        pi.fx += f.x;  pi.fy += f.y;  pi.fz += f.z;
        if (m_system->record_force_type())
          pi.add_force_type("vp", f.x, f.y, f.z);
      }
      else
      {
        Face& face = faces[m_source[k]];
        for (int w : face.vertices)
        {
          Vector3d f = -alpha*(m_grad[k]*face.get_jacobian(w));
          Particle& pw = m_system->get_particle(w);
          pw.fx += f.x;  pw.fy += f.y;  pw.fz += f.z;
          if (m_system->record_force_type())
            pw.add_force_type("vp", f.x, f.y, f.z);
        }
      }
    }
    
    // Cell stress
    if (m_compute_stress && area > 0.0)
    {
      double s[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
      for (int k = 0; k < m; k++)
      {
        Vector3d dr = m_corners[k] - V.r;
        double g[3] = {m_grad[k].x, m_grad[k].y, m_grad[k].z};
        double d[3] = {dr.x, dr.y, dr.z};
        for (int a = 0; a < 3; a++)
          for (int b = 0; b < 3; b++)
            s[a][b] += g[a]*d[b];
      }
      double fact = alpha/area;
      pi.s_xx += fact*s[0][0];  pi.s_xy += fact*s[0][1];  pi.s_xz += fact*s[0][2];
      pi.s_yx += fact*s[1][0];  pi.s_yy += fact*s[1][1];  pi.s_yz += fact*s[1][2];
      pi.s_zx += fact*s[2][0];  pi.s_zy += fact*s[2][1];  pi.s_zz += fact*s[2][2];
    }
    
    m_potential_energy += alpha*cell_energy;
    if (m_system->compute_per_particle_energy())
      pi.add_pot_energy("vp", alpha*cell_energy);
  }
}
