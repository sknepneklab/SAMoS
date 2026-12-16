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
 * \file integrator_rel_velocity_wet.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 16-Dec-2026
 * \brief Overdamped dynamics of cell tissues with wet (cell-cell) friction.
 */

#include "integrator_rel_velocity_wet.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace
{
  typedef IntegratorRelVelocityWet::Block Block;
  
  [[noreturn]] void fail(const MessengerPtr& msg, const string& message)
  {
    msg->msg(Messenger::ERROR, "rel_velocity_wet: " + message);
    throw runtime_error("rel_velocity_wet: " + message);
  }
  
  Block zero_block() { Block b; for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) b.m[a][c] = 0.0; return b; }
  Block identity_block(double s = 1.0) { Block b = zero_block(); for (int a = 0; a < 3; a++) b.m[a][a] = s; return b; }
  
  void add_scaled(Block& to, const Block& b, double s) { for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) to.m[a][c] += s*b.m[a][c]; }
  
  //! to += s A^T A
  void add_ata(Block& to, const Block& A, double s)
  {
    for (int a = 0; a < 3; a++)
      for (int c = 0; c < 3; c++)
        to.m[a][c] += s*(A.m[0][a]*A.m[0][c] + A.m[1][a]*A.m[1][c] + A.m[2][a]*A.m[2][c]);
  }
  
  double frobenius(const Block& b) { double s = 0.0; for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) s += b.m[a][c]*b.m[a][c]; return sqrt(s); }
  
  //! out += J v (v and out are 3 vectors)
  void add_mv(double* out, const Block& J, const double* v, double s = 1.0)
  {
    for (int a = 0; a < 3; a++) out[a] += s*(J.m[a][0]*v[0] + J.m[a][1]*v[1] + J.m[a][2]*v[2]);
  }
  
  //! out += J^T g
  void add_mtv(double* out, const Block& J, const double* g)
  {
    for (int a = 0; a < 3; a++) out[a] += J.m[0][a]*g[0] + J.m[1][a]*g[1] + J.m[2][a]*g[2];
  }
  
  //! Inverse of a symmetric positive definite 3x3 matrix (Cholesky). \return false if not positive definite
  bool spd_inverse(const Block& A, Block& inv)
  {
    double scale = std::max({fabs(A.m[0][0]), fabs(A.m[1][1]), fabs(A.m[2][2])});
    if (!(scale > 0.0) || !std::isfinite(scale)) return false;
    double L[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (int a = 0; a < 3; a++)
    {
      for (int c = 0; c <= a; c++)
      {
        double s = 0.5*(A.m[a][c] + A.m[c][a]);
        for (int k = 0; k < c; k++) s -= L[a][k]*L[c][k];
        if (a == c)
        {
          if (s <= 1e-12*scale) return false;
          L[a][a] = sqrt(s);
        }
        else
          L[a][c] = s/L[c][c];
      }
    }
    // inverse of L, then inv = L^-T L^-1
    double Li[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (int a = 0; a < 3; a++)
    {
      Li[a][a] = 1.0/L[a][a];
      for (int c = 0; c < a; c++)
      {
        double s = 0.0;
        for (int k = c; k < a; k++) s -= L[a][k]*Li[k][c];
        Li[a][c] = s/L[a][a];
      }
    }
    for (int a = 0; a < 3; a++)
      for (int c = 0; c < 3; c++)
      {
        double s = 0.0;
        for (int k = std::max(a, c); k < 3; k++) s += Li[k][a]*Li[k][c];
        inv.m[a][c] = s;
      }
    return true;
  }
  
  double dot(const vector<double>& a, const vector<double>& b)
  {
    double s = 0.0;
    for (size_t k = 0; k < a.size(); k++) s += a[k]*b[k];
    return s;
  }
  
  //! Union-find
  int root(vector<int>& parent, int a) { while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; } return a; }
  
  const char* friction_keys[4] = {"gamma", "zeta_cell", "zeta_vertex", "eta_shape"};
}

const vector<string>& IntegratorRelVelocityWet::mechanisms()
{
  static const vector<string> names = {"dry", "cell_contact", "vertex_edge", "cell_shape"};
  return names;
}

IntegratorRelVelocityWet::IntegratorRelVelocityWet(SystemPtr sys, MessengerPtr msg, PotentialPtr pot, AlignerPtr align, NeighbourListPtr nlist, ConstrainerPtr cons, ValuePtr temp, pairs_type& param) 
  : Integrator(sys, msg, pot, align, nlist, cons, temp, param), m_N(0)
{
  for (const char* key : {"gamma", "zeta_cell", "zeta_vertex", "eta_shape", "include_boundary", "frame", "force_balance", 
                          "force_balance_atol", "force_balance_rtol", "solver_tolerance", "solver_max_iter", "max_move", "temperature"})
    m_known_params.push_back(key);
  string unknown = this->params_ok(param);
  if (unknown != "")
    fail(m_msg, "unknown parameter \"" + unknown + "\".");
  
  m_coef = {{"gamma", 0.0}, {"zeta_cell", 1.0}, {"zeta_vertex", 0.0}, {"eta_shape", 0.0}};
  for (const char* key : friction_keys)
    this->read_coefficient(param, key, m_coef, "integrator.rel_velocity_wet.");
  
  auto number = [&](const string& key, double def) -> double
  {
    if (param.find(key) == param.end()) return def;
    double val = lexical_cast<double>(param[key]);
    if (!std::isfinite(val))
      fail(m_msg, key + " has to be finite.");
    m_msg->msg(Messenger::INFO, "rel_velocity_wet: " + key + " set to " + param[key] + ".");
    return val;
  };
  auto choice = [&](const string& key, const string& def, const vector<string>& allowed) -> string
  {
    string val = (param.find(key) != param.end()) ? param[key] : def;
    if (std::find(allowed.begin(), allowed.end(), val) == allowed.end())
    {
      string options;
      for (const string& a : allowed) options += (options.empty() ? "" : ", ") + a;
      fail(m_msg, "unknown " + key + " \"" + val + "\" (use " + options + ").");
    }
    m_msg->write_config("integrator.rel_velocity_wet." + key, val);
    return val;
  };
  
  m_include_boundary = (param.find("include_boundary") != param.end());
  m_msg->msg(Messenger::INFO, string("rel_velocity_wet: boundary cells are ") + (m_include_boundary ? "" : "not ") + "cells (their polygons are closed through the cell centre).");
  m_frame = choice("frame", "auto", {"auto", "zero_mean", "lab"});
  m_force_balance = choice("force_balance", "error", {"error", "frame_reaction"});
  m_balance_atol = number("force_balance_atol", 1e-12);
  m_balance_rtol = number("force_balance_rtol", 1e-10);
  if (m_balance_atol < 0.0 || m_balance_rtol < 0.0)
    fail(m_msg, "force_balance_atol and force_balance_rtol have to be non-negative.");
  m_tol = number("solver_tolerance", 1e-10);
  if (!(m_tol > 0.0))
    fail(m_msg, "solver_tolerance has to be positive.");
  double max_iter = number("solver_max_iter", 10000);
  if (max_iter < 1 || max_iter != floor(max_iter) || max_iter > 1e9)
    fail(m_msg, "solver_max_iter has to be a positive integer.");
  m_max_iter = static_cast<int>(max_iter);
  m_max_move = number("max_move", -1.0);
  if (m_max_move == 0.0)
    fail(m_msg, "max_move has to be negative (no limit) or positive.");
  if (number("temperature", 0.0) != 0.0)
    fail(m_msg, "temperature has to be zero: this integrator has no thermal noise.");
  
  m_msg->write_config("integrator.rel_velocity_wet.include_boundary", m_include_boundary ? "true" : "false");
  m_msg->write_config("integrator.rel_velocity_wet.force_balance_atol", lexical_cast<string>(m_balance_atol));
  m_msg->write_config("integrator.rel_velocity_wet.force_balance_rtol", lexical_cast<string>(m_balance_rtol));
  m_msg->write_config("integrator.rel_velocity_wet.solver_tolerance", lexical_cast<string>(m_tol));
  m_msg->write_config("integrator.rel_velocity_wet.solver_max_iter", lexical_cast<string>(m_max_iter));
  m_msg->write_config("integrator.rel_velocity_wet.max_move", lexical_cast<string>(m_max_move));
  for (const string& name : mechanisms())
    m_forces[name] = vector<double>();
  m_forces["total"] = vector<double>();
}

void IntegratorRelVelocityWet::read_coefficient(pairs_type& param, const string& key, map<string, double>& target, const string& prefix)
{
  if (param.find(key) != param.end())
  {
    double val = lexical_cast<double>(param[key]);
    if (!std::isfinite(val) || val < 0.0)
      fail(m_msg, key + " has to be a non-negative number.");
    target[key] = val;
    const string base = "integrator.rel_velocity_wet.";
    string scope = (prefix.compare(0, base.size(), base) == 0) ? prefix.substr(base.size()) : prefix;   // e.g. "type_2."
    m_msg->msg(Messenger::INFO, "rel_velocity_wet: " + scope + key + " set to " + param[key] + ".");
  }
  if (target.find(key) != target.end())
    m_msg->write_config(prefix + key, lexical_cast<string>(target[key]));
}

void IntegratorRelVelocityWet::set_type_parameters(pairs_type& param)
{
  if (param.find("type") == param.end())
    fail(m_msg, "particle type (type) has to be given for type parameters.");
  for (pairs_type::iterator it = param.begin(); it != param.end(); it++)
    if (it->first != "type" && std::find(friction_keys, friction_keys + 4, it->first) == friction_keys + 4)
      fail(m_msg, "unknown type parameter \"" + it->first + "\" (use gamma, zeta_cell, zeta_vertex or eta_shape).");
  int type = lexical_cast<int>(param["type"]);
  if (type < 1 || type > m_system->get_ntypes())
    fail(m_msg, "particle type " + param["type"] + " does not exist.");
  for (const char* key : friction_keys)
    this->read_coefficient(param, key, m_type_coef[type], "integrator.rel_velocity_wet.type_" + param["type"] + ".");
}

double IntegratorRelVelocityWet::coefficient(int type, const string& key) const
{
  auto t = m_type_coef.find(type);
  if (t != m_type_coef.end())
  {
    auto c = t->second.find(key);
    if (c != t->second.end())
      return c->second;
  }
  return m_coef.at(key);
}

/*! Build the rates of the current configuration from the cell mesh */
void IntegratorRelVelocityWet::assemble()
{
  Mesh& mesh = m_system->get_mesh();
  m_N = m_system->size();
  if (mesh.size() == 0)
    fail(m_msg, "there is no cell mesh. Use a neighbour list with triangulation=True (tissue simulations).");
  if (mesh.size() != m_N)
    fail(m_msg, "the cell mesh does not match the particles (" + lexical_cast<string>(mesh.size()) + " vertices, " + 
                lexical_cast<string>(m_N) + " particles). Rebuild the neighbour list.");
  vector<Vertex>& vertices = mesh.get_vertices();
  vector<Face>& faces = mesh.get_faces();
  
  m_free = m_system->get_group(m_group_name)->get_particles();
  m_slot.assign(m_N, -1);
  for (size_t k = 0; k < m_free.size(); k++)
    m_slot[m_free[k]] = k;
  m_gamma.assign(m_N, 0.0);
  for (int i : m_free)
    m_gamma[i] = this->coefficient(m_system->get_particle(i).get_type(), "gamma");
  
  // Cells (particles with a polygon)
  vector<bool> cell(m_N, false);
  for (int i = 0; i < m_N; i++)
  {
    Vertex& V = vertices[i];
    if (!m_system->get_particle(i).in_tissue || !V.attached) continue;
    if (V.boundary && !m_include_boundary) continue;
    if (V.dual.size() >= 3) cell[i] = true;    // corners: the faces around it (boundary: the centre and all faces but the hole)
  }
  
  // Corners of the cell polygons and the cells' rates
  m_nodes.clear();  m_contacts.clear();  m_edges.clear();  m_cells.clear();
  map<int, int> face_node;
  auto node_of_face = [&](int f) -> int
  {
    auto it = face_node.find(f);
    if (it != face_node.end()) return it->second;
    Face& face = faces[f];
    if (face.is_hole || face.drcdr.size() != face.vertices.size())
      fail(m_msg, "face " + lexical_cast<string>(f) + " has no centre Jacobian.");
    Node node;
    node.particles = face.vertices;
    for (const Matrix3d& J : face.drcdr)
    {
      Block b;
      for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) b.m[a][c] = J.M[a][c];
      node.jacobian.push_back(b);
    }
    m_nodes.push_back(node);
    face_node[f] = m_nodes.size() - 1;
    return m_nodes.size() - 1;
  };
  struct PendingEdge { int i, f, g, across; };
  vector<PendingEdge> pending;
  for (int i = 0; i < m_N; i++)
  {
    if (!cell[i]) continue;
    Vertex& V = vertices[i];
    int type = m_system->get_particle(i).get_type();
    vector<int> nodes, across;
    int n = V.dual.size();
    if (!V.boundary)
    {
      for (int k = 0; k < n; k++)
      {
        nodes.push_back(node_of_face(V.dual[k]));
        across.push_back(V.dual_neighbour_map[(k + 1) % n]);
      }
    }
    else    // closed through the cell centre; the last face of the dual is the hole
    {
      Node centre;
      centre.particles.push_back(i);
      centre.jacobian.push_back(identity_block());
      m_nodes.push_back(centre);
      nodes.push_back(m_nodes.size() - 1);
      across.push_back(-1);
      for (int k = 0; k < n - 1; k++)
      {
        nodes.push_back(node_of_face(V.dual[k]));
        across.push_back((k < n - 2) ? V.dual_neighbour_map[k + 1] : -1);
      }
    }
    int m = nodes.size();
    for (int k = 0; k < m; k++)
    {
      m_nodes[nodes[k]].zeta += this->coefficient(type, "zeta_vertex");
      m_nodes[nodes[k]].ncells++;
      int a = across[k];
      bool shared = (a >= 0 && a < m_N && cell[a]);
      if (shared && a < i) continue;      // counted from the other cell
      pending.push_back(PendingEdge{i, nodes[k], nodes[(k + 1) % m], shared ? a : -1});
    }
    double eta = this->coefficient(type, "eta_shape");
    if (eta > 0.0)
      m_cells.push_back(Cell{i, nodes, eta/m});
  }
  for (const PendingEdge& e : pending)
  {
    const Node& f = m_nodes[e.f];
    const Node& g = m_nodes[e.g];
    double w = 0.5*(f.zeta/f.ncells + g.zeta/g.ncells);
    if (w > 0.0)
      m_edges.push_back(EdgeRate{e.f, e.g, w});
    if (e.across >= 0 && (m_slot[e.i] >= 0 || m_slot[e.across] >= 0))
    {
      double wc = 0.5*(this->coefficient(m_system->get_particle(e.i).get_type(), "zeta_cell") + 
                       this->coefficient(m_system->get_particle(e.across).get_type(), "zeta_cell"));
      if (wc > 0.0)
        m_contacts.push_back(Contact{e.i, e.across, wc});
    }
  }
}

/*! Check that the friction matrix is positive definite apart from uniform translations of 
 *  freely translating components and set up the gauges of these components.
 *
 *  Null vectors of D are annihilated by every rate. Dry and cell contact rates leave only uniform 
 *  translations t_C of the connected components C of the contact graph that have no dry friction 
 *  and no contact with particles that do not move (candidates). A vertex-edge or shape rate 
 *  changes under t_C by Delta_C t_C, with Delta_C the sum of its coefficient blocks over the 
 *  particles of C. The translation of C is then damped by M_C = sum w Delta_C^T Delta_C: C is 
 *  anchored if M_C is positive definite and translates freely if M_C = 0. Partially damped 
 *  translations and rates that couple translations of different candidates are rejected. */
void IntegratorRelVelocityWet::certify()
{
  int nf = m_free.size();
  vector<int> parent(nf);
  std::iota(parent.begin(), parent.end(), 0);
  vector<bool> anchored(nf, false);
  for (int k = 0; k < nf; k++)
    if (m_gamma[m_free[k]] > 0.0) anchored[k] = true;
  for (const Contact& c : m_contacts)
  {
    int a = m_slot[c.i], b = m_slot[c.j];
    if (a >= 0 && b >= 0)
      parent[root(parent, a)] = root(parent, b);
    else
      anchored[a >= 0 ? a : b] = true;     // in contact with a particle that does not move
  }
  map<int, vector<int> > components;
  map<int, bool> component_anchored;
  for (int k = 0; k < nf; k++)
  {
    int r = root(parent, k);
    components[r].push_back(k);
    if (anchored[k]) component_anchored[r] = true;
  }
  vector<vector<int> > candidates;
  vector<int> candidate_of(nf, -1);
  for (auto& c : components)
    if (!component_anchored[c.first])
    {
      for (int k : c.second) candidate_of[k] = candidates.size();
      candidates.push_back(c.second);
    }
  m_gauges.clear();
  if (candidates.empty()) return;
  auto id_of = [&](int c) { return lexical_cast<string>(m_system->get_particle(m_free[candidates[c][0]]).get_id()); };
  
  // S[n][c]: velocity of corner n per unit translation of candidate c
  vector<map<int, Block> > S(m_nodes.size());
  for (size_t n = 0; n < m_nodes.size(); n++)
    for (size_t k = 0; k < m_nodes[n].particles.size(); k++)
    {
      int s = m_slot[m_nodes[n].particles[k]];
      if (s >= 0 && candidate_of[s] >= 0)
      {
        auto it = S[n].find(candidate_of[s]);
        if (it == S[n].end()) it = S[n].insert(std::make_pair(candidate_of[s], zero_block())).first;
        add_scaled(it->second, m_nodes[n].jacobian[k], 1.0);
      }
    }
  vector<Block> M(candidates.size(), zero_block());
  double wmax = 0.0;
  // A rate sum_k c_k u_{n_k} with sum_k c_k = 0 (all vertex-edge and shape rates)
  auto rate = [&](const vector<int>& nodes, const vector<double>& c, double w, const string& what)
  {
    wmax = std::max(wmax, w);
    std::set<int> involved;
    for (int n : nodes) for (auto& s : S[n]) involved.insert(s.first);
    int damped = -1;
    for (int g : involved)
    {
      Block delta = zero_block();
      for (size_t k = 0; k < nodes.size(); k++)
      {
        auto it = S[nodes[k]].find(g);
        if (it != S[nodes[k]].end()) add_scaled(delta, it->second, c[k]);
      }
      if (frobenius(delta) <= 1e-9) continue;       // the rate does not change under this translation
      if (damped >= 0)
        fail(m_msg, what + " friction couples the translations of the components of particles " + id_of(damped) + " and " + id_of(g) + 
                    ", which have no dry friction and no contacts with particles that do not move. Add dry friction (gamma) or cell contact friction.");
      damped = g;
      add_ata(M[g], delta, w);
    }
  };
  for (const EdgeRate& e : m_edges) rate({e.f, e.g}, {-1.0, 1.0}, e.w, "vertex-edge");
  for (const Cell& c : m_cells)
  {
    int m = c.nodes.size();
    for (int k = 0; k < m; k++)
    {
      vector<double> coef(m, -1.0/m);
      coef[k] += 1.0;
      rate(c.nodes, coef, c.w, "cell shape");
    }
  }
  for (size_t g = 0; g < candidates.size(); g++)
  {
    Block inv;
    if (spd_inverse(M[g], inv) && std::min({M[g].m[0][0], M[g].m[1][1], M[g].m[2][2]}) > 1e-10*wmax)
      continue;                                     // anchored through the corners of its cells
    if (frobenius(M[g]) > 1e-12*std::max(wmax, 1.0))
      fail(m_msg, "the translation of the component of particle " + id_of(g) + " is only partly damped (it has no dry friction and no contacts "
                  "with particles that do not move). Add dry friction (gamma) or anchors.");
    if (candidates[g].size() < 2)
      fail(m_msg, "particle " + id_of(g) + " is damped neither by dry friction nor by cell contacts. Set gamma > 0 for its type, include "
                  "it as a cell (e.g. include_boundary for boundary cells) or remove it from the integrated group.");
    if (m_frame == "lab")
      fail(m_msg, "frame lab: the component of particle " + id_of(g) + " can translate freely (no dry friction and no contact with "
                  "particles that do not move). Use frame auto or add dry friction.");
    m_gauges.push_back(candidates[g]);
  }
}

/*! Inverse 3x3 diagonal blocks of the friction matrix (block Jacobi preconditioner) */
void IntegratorRelVelocityWet::precondition()
{
  int nf = m_free.size();
  vector<Block> diag(nf, zero_block());
  for (int k = 0; k < nf; k++)
    add_scaled(diag[k], identity_block(), m_gamma[m_free[k]]);
  for (const Contact& c : m_contacts)
  {
    if (m_slot[c.i] >= 0) add_scaled(diag[m_slot[c.i]], identity_block(), c.w);
    if (m_slot[c.j] >= 0) add_scaled(diag[m_slot[c.j]], identity_block(), c.w);
  }
  // Coefficient blocks of a row (sum over corners c_n J_{n,i}) for each particle
  map<int, Block> A;
  auto collect = [&](int n, double s)
  {
    const Node& node = m_nodes[n];
    for (size_t k = 0; k < node.particles.size(); k++)
    {
      if (m_slot[node.particles[k]] < 0) continue;
      auto it = A.find(node.particles[k]);
      if (it == A.end()) it = A.insert(std::make_pair(node.particles[k], zero_block())).first;
      add_scaled(it->second, node.jacobian[k], s);
    }
  };
  for (const EdgeRate& e : m_edges)
  {
    A.clear();
    collect(e.g, 1.0);
    collect(e.f, -1.0);
    for (auto& a : A) add_ata(diag[m_slot[a.first]], a.second, e.w);
  }
  for (const Cell& c : m_cells)
  {
    // sum_k (J_k - S)^T (J_k - S) = sum_k J_k^T J_k - m S^T S, with S the mean of J_k over the corners
    int m = c.nodes.size();
    A.clear();
    for (int n : c.nodes) collect(n, 1.0/m);
    for (auto& a : A) add_ata(diag[m_slot[a.first]], a.second, -c.w*m);
    for (int n : c.nodes)
    {
      const Node& node = m_nodes[n];
      for (size_t k = 0; k < node.particles.size(); k++)
        if (m_slot[node.particles[k]] >= 0)
          add_ata(diag[m_slot[node.particles[k]]], node.jacobian[k], c.w);
    }
  }
  m_precond.assign(nf, zero_block());
  for (int k = 0; k < nf; k++)
    if (!spd_inverse(diag[k], m_precond[k]))
      fail(m_msg, "particle " + lexical_cast<string>(m_system->get_particle(m_free[k]).get_id()) + 
                  " is not damped in all directions (singular friction). Set gamma > 0 or zeta_cell > 0.");
}

void IntegratorRelVelocityWet::apply(const vector<double>& x, vector<double>& y, map<string, vector<double> >* split, map<string, double>* power) const
{
  int N = m_N;
  y.assign(3*N, 0.0);
  vector<double> u(3*m_nodes.size(), 0.0);
  for (size_t n = 0; n < m_nodes.size(); n++)
    for (size_t k = 0; k < m_nodes[n].particles.size(); k++)
      add_mv(&u[3*n], m_nodes[n].jacobian[k], &x[3*m_nodes[n].particles[k]]);
  vector<double> g_edge(3*m_nodes.size(), 0.0), g_shape(3*m_nodes.size(), 0.0);
  vector<double> f_dry, f_contact;
  if (split) { f_dry.assign(3*N, 0.0); f_contact.assign(3*N, 0.0); }
  vector<double>& yd = split ? f_dry : y;
  vector<double>& yc = split ? f_contact : y;
  double p_dry = 0.0, p_contact = 0.0, p_edge = 0.0, p_shape = 0.0;
  
  for (int i : m_free)
    for (int a = 0; a < 3; a++)
    {
      yd[3*i + a] += m_gamma[i]*x[3*i + a];
      p_dry += m_gamma[i]*x[3*i + a]*x[3*i + a];
    }
  for (const Contact& c : m_contacts)
    for (int a = 0; a < 3; a++)
    {
      double r = x[3*c.i + a] - x[3*c.j + a];
      yc[3*c.i + a] += c.w*r;
      yc[3*c.j + a] -= c.w*r;
      p_contact += c.w*r*r;
    }
  for (const EdgeRate& e : m_edges)
    for (int a = 0; a < 3; a++)
    {
      double r = u[3*e.g + a] - u[3*e.f + a];
      g_edge[3*e.g + a] += e.w*r;
      g_edge[3*e.f + a] -= e.w*r;
      p_edge += e.w*r*r;
    }
  for (const Cell& c : m_cells)
  {
    double U[3] = {0.0, 0.0, 0.0};
    for (int n : c.nodes) for (int a = 0; a < 3; a++) U[a] += u[3*n + a]/c.nodes.size();
    // the rates u_k - U sum up to zero, so their forces on the mean vanish
    for (int n : c.nodes)
      for (int a = 0; a < 3; a++)
      {
        double r = u[3*n + a] - U[a];
        g_shape[3*n + a] += c.w*r;
        p_shape += c.w*r*r;
      }
  }
  vector<double> f_edge, f_shape;
  if (split) { f_edge.assign(3*N, 0.0); f_shape.assign(3*N, 0.0); }
  vector<double>& ye = split ? f_edge : y;
  vector<double>& ys = split ? f_shape : y;
  for (size_t n = 0; n < m_nodes.size(); n++)
    for (size_t k = 0; k < m_nodes[n].particles.size(); k++)
    {
      int p = m_nodes[n].particles[k];
      add_mtv(&ye[3*p], m_nodes[n].jacobian[k], &g_edge[3*n]);
      add_mtv(&ys[3*p], m_nodes[n].jacobian[k], &g_shape[3*n]);
    }
  if (split)
  {
    for (int k = 0; k < 3*N; k++) y[k] = f_dry[k] + f_contact[k] + f_edge[k] + f_shape[k];
    // friction forces are -D v
    auto negate = [](vector<double>& f) { for (double& v : f) v = -v; return f; };
    (*split)["dry"] = negate(f_dry);
    (*split)["cell_contact"] = negate(f_contact);
    (*split)["vertex_edge"] = negate(f_edge);
    (*split)["cell_shape"] = negate(f_shape);
    vector<double> total(y);
    (*split)["total"] = negate(total);
  }
  if (power)
  {
    (*power)["power_dry"] = p_dry;
    (*power)["power_cell_contact"] = p_contact;
    (*power)["power_vertex_edge"] = p_edge;
    (*power)["power_cell_shape"] = p_shape;
    (*power)["power_total"] = p_dry + p_contact + p_edge + p_shape;
  }
}

void IntegratorRelVelocityWet::project(vector<double>& x) const
{
  for (const vector<int>& g : m_gauges)
    for (int a = 0; a < 3; a++)
    {
      double mean = 0.0;
      for (int k : g) mean += x[3*k + a];
      mean /= g.size();
      for (int k : g) x[3*k + a] -= mean;
    }
}

/*! Solve D v = b by the preconditioned conjugate gradient method, in the space orthogonal 
 *  to the uniform translations of unanchored components */
vector<double> IntegratorRelVelocityWet::solve(vector<double> b, const vector<double>& guess)
{
  int nf = m_free.size();
  vector<double> full(3*m_N, 0.0), Dfull;
  auto A = [&](const vector<double>& x, vector<double>& y)
  {
    for (int k = 0; k < nf; k++) for (int a = 0; a < 3; a++) full[3*m_free[k] + a] = x[3*k + a];
    this->apply(full, Dfull);
    y.resize(3*nf);
    for (int k = 0; k < nf; k++) for (int a = 0; a < 3; a++) y[3*k + a] = Dfull[3*m_free[k] + a];
  };
  auto precond = [&](const vector<double>& r, vector<double>& z)
  {
    z.assign(3*nf, 0.0);
    for (int k = 0; k < nf; k++) add_mv(&z[3*k], m_precond[k], &r[3*k]);
    this->project(z);
  };
  
  double bnorm = sqrt(dot(b, b));
  m_diagnostics["iterations"] = 0;
  m_diagnostics["residual"] = 0.0;
  m_diagnostics["relative_residual"] = 0.0;
  vector<double> x(3*nf, 0.0);
  if (nf == 0 || bnorm == 0.0)
    return x;
  if (!std::isfinite(bnorm))
    fail(m_msg, "forces are not finite.");
  x = guess;
  for (double& v : x) if (!std::isfinite(v)) v = 0.0;
  this->project(x);
  vector<double> r(3*nf), z, p, Ap;
  A(x, Ap);
  for (int k = 0; k < 3*nf; k++) r[k] = b[k] - Ap[k];
  precond(r, z);
  p = z;
  double rz = dot(r, z);
  int it = 0;
  double rnorm = sqrt(dot(r, r));
  while (rnorm > m_tol*bnorm && it < m_max_iter)
  {
    A(p, Ap);
    double pAp = dot(p, Ap);
    if (!(pAp > 0.0))
      fail(m_msg, "the friction matrix is not positive definite on the free motions (conjugate gradient breakdown).");
    double alpha = rz/pAp;
    for (int k = 0; k < 3*nf; k++) { x[k] += alpha*p[k];  r[k] -= alpha*Ap[k]; }
    rnorm = sqrt(dot(r, r));
    it++;
    if (rnorm <= m_tol*bnorm) break;
    precond(r, z);
    double rz_new = dot(r, z);
    double beta = rz_new/rz;
    rz = rz_new;
    for (int k = 0; k < 3*nf; k++) p[k] = z[k] + beta*p[k];
  }
  this->project(x);
  // the actual residual
  A(x, Ap);
  for (int k = 0; k < 3*nf; k++) r[k] = b[k] - Ap[k];
  double res = sqrt(dot(r, r));
  m_diagnostics["iterations"] = it;
  m_diagnostics["residual"] = res;
  m_diagnostics["relative_residual"] = res/bnorm;
  if (!std::isfinite(res) || res > 10.0*m_tol*bnorm)
    fail(m_msg, "the conjugate gradient solver did not converge in " + lexical_cast<string>(it) + " iterations (relative residual " + 
                lexical_cast<string>(res/bnorm) + "). Increase solver_max_iter or solver_tolerance, or check the friction coefficients.");
  return x;
}

/*! Forces on the integrated particles, with the net force on unanchored components checked or removed */
vector<double> IntegratorRelVelocityWet::forces() const
{
  int nf = m_free.size();
  vector<double> b(3*nf);
  for (int k = 0; k < nf; k++)
  {
    Particle& p = m_system->get_particle(m_free[k]);
    b[3*k] = p.fx;  b[3*k + 1] = p.fy;  b[3*k + 2] = p.fz;
  }
  return b;
}

vector<double> IntegratorRelVelocityWet::solve_velocities()
{
  this->assemble();
  this->certify();
  this->precondition();
  vector<double> b = this->forces();
  double max_net = 0.0, reaction = 0.0;
  for (size_t g = 0; g < m_gauges.size(); g++)
    for (int a = 0; a < 3; a++)
    {
      double net = 0.0, scale = 0.0;
      for (int k : m_gauges[g]) { net += b[3*k + a]; scale += fabs(b[3*k + a]); }
      double tol = m_balance_atol + m_balance_rtol*scale;
      if (m_force_balance == "error" && fabs(net) > tol)
      {
        std::ostringstream out;
        out << "net force " << net << " along " << "xyz"[a] << " on the component of particle " 
            << m_system->get_particle(m_free[m_gauges[g][0]]).get_id() << " (tolerance " << tol << "), which can translate freely. "
            << "Balance the forces, add dry friction or anchors, or use force_balance frame_reaction.";
        fail(m_msg, out.str());
      }
      max_net = std::max(max_net, fabs(net));
      reaction += net*net;
      for (int k : m_gauges[g]) b[3*k + a] -= net/m_gauges[g].size();
    }
  m_diagnostics["max_net_force"] = max_net;
  m_diagnostics["frame_reaction"] = sqrt(reaction);
  
  int nf = m_free.size();
  vector<double> guess(3*nf);
  for (int k = 0; k < nf; k++)
  {
    Particle& p = m_system->get_particle(m_free[k]);
    guess[3*k] = p.vx;  guess[3*k + 1] = p.vy;  guess[3*k + 2] = p.vz;
  }
  vector<double> v = this->solve(b, guess);
  vector<double> full(3*m_N, 0.0);
  for (int k = 0; k < nf; k++) for (int a = 0; a < 3; a++) full[3*m_free[k] + a] = v[3*k + a];
  for (double val : full)
    if (!std::isfinite(val))
      fail(m_msg, "velocities are not finite.");
  
  map<string, double> power;
  vector<double> Dv;
  this->apply(full, Dv, &m_forces, &power);
  for (auto& p : power) m_diagnostics[p.first] = p.second;
  m_diagnostics["integrated_particles"] = nf;
  m_diagnostics["gauges"] = m_gauges.size();
  m_diagnostics["rate_count_dry"] = std::count_if(m_free.begin(), m_free.end(), [&](int i) { return m_gamma[i] > 0.0; });
  m_diagnostics["rate_count_cell_contact"] = m_contacts.size();
  m_diagnostics["rate_count_vertex_edge"] = m_edges.size();
  size_t shape_rates = 0;
  for (const Cell& c : m_cells) shape_rates += c.nodes.size();
  m_diagnostics["rate_count_cell_shape"] = shape_rates;
  return full;
}

void IntegratorRelVelocityWet::integrate()
{
  vector<double> v = this->solve_velocities();
  if (m_max_move > 0.0)
    for (int i : m_free)
    {
      double d = m_dt*sqrt(v[3*i]*v[3*i] + v[3*i + 1]*v[3*i + 1] + v[3*i + 2]*v[3*i + 2]);
      if (d > m_max_move)
        fail(m_msg, "particle " + lexical_cast<string>(m_system->get_particle(i).get_id()) + " would move by " + lexical_cast<string>(d) + 
                    " > max_move = " + lexical_cast<string>(m_max_move) + ". The step was rejected; use a smaller time step.");
    }
  if (m_system->record_force_type())
    for (int i = 0; i < m_N; i++)
    {
      Particle& p = m_system->get_particle(i);
      for (const string& name : mechanisms())
      {
        const vector<double>& f = m_forces[name];
        p.set_force_type("wet_" + name, f[3*i], f[3*i + 1], f[3*i + 2]);
      }
    }
  for (int i : m_free)
  {
    Particle& p = m_system->get_particle(i);
    p.vx = v[3*i];  p.vy = v[3*i + 1];  p.vz = v[3*i + 2];
    p.x += m_dt*p.vx;
    p.y += m_dt*p.vy;
    p.z += m_dt*p.vz;
    m_constrainer->enforce(p);
    p.age += m_dt;
  }
  m_system->update_mesh();
}

const vector<double>& IntegratorRelVelocityWet::get_friction_forces(const string& mechanism) const
{
  auto it = m_forces.find(mechanism);
  if (it == m_forces.end())
    throw runtime_error("rel_velocity_wet: unknown friction mechanism \"" + mechanism + "\" (use dry, cell_contact, vertex_edge, cell_shape or total).");
  return it->second;
}

vector<double> IntegratorRelVelocityWet::friction_matrix(vector<int>& particles)
{
  this->assemble();
  particles = m_free;
  int nf = m_free.size();
  vector<double> D(9*nf*nf, 0.0), x(3*m_N, 0.0), y;
  for (int k = 0; k < nf; k++)
    for (int a = 0; a < 3; a++)
    {
      x[3*m_free[k] + a] = 1.0;
      this->apply(x, y);
      x[3*m_free[k] + a] = 0.0;
      for (int l = 0; l < nf; l++)
        for (int c = 0; c < 3; c++)
          D[(3*l + c)*3*nf + 3*k + a] = y[3*m_free[l] + c];
    }
  return D;
}
