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
 * \file configuration.cpp
 * \author Rastko Sknepnek, sknepnek@gmail.com
 * \date 13-Dec-2026
 * \brief Reading and writing of JSON configurations (see configuration.hpp for the format).
 */

#include "configuration.hpp"
#include "system.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace samos
{

namespace
{
  using json = nlohmann::json;
  using ojson = nlohmann::ordered_json;

  //! Report an error at a location in the document
  [[noreturn]] void fail(const std::string& path, const std::string& what)
  {
    throw std::runtime_error("JSON configuration: " + path + ": " + what);
  }

  //! Join a path and a key
  std::string at(const std::string& path, const std::string& key)
  {
    return path.empty() ? key : path + "." + key;
  }

  //! Join a path and an array index
  std::string at(const std::string& path, std::size_t index)
  {
    return path + "[" + std::to_string(index) + "]";
  }

  /*! Parse a JSON document. Unlike the default parser, duplicate keys in an object are errors
   *  (otherwise the last value would silently win).
   */
  json strict_parse(const std::string& text, const std::string& source)
  {
    std::vector<std::set<std::string> > seen;   // keys seen in the current object at each depth
    auto callback = [&](int depth, json::parse_event_t event, json& value) -> bool
    {
      if (event == json::parse_event_t::object_start)
      {
        if (seen.size() < static_cast<std::size_t>(depth) + 2) seen.resize(depth + 2);
        seen[depth + 1].clear();
      }
      else if (event == json::parse_event_t::key)
      {
        if (seen.size() < static_cast<std::size_t>(depth) + 1) seen.resize(depth + 1);
        if (!seen[depth].insert(value.get<std::string>()).second)
          throw std::runtime_error("JSON configuration " + source + ": duplicate key \"" + value.get<std::string>() + "\".");
      }
      return true;
    };
    try
    {
      return json::parse(text, callback);
    }
    catch (json::exception& e)
    {
      throw std::runtime_error("JSON configuration " + source + ": " + e.what());
    }
  }

  //! Check that j is an object with only allowed keys
  void check_keys(const json& j, std::initializer_list<const char*> allowed, const std::string& path)
  {
    if (!j.is_object())
      fail(path.empty() ? "document" : path, "expected an object");
    std::set<std::string> names(allowed.begin(), allowed.end());
    for (auto it = j.begin(); it != j.end(); ++it)
      if (!names.count(it.key()))
      {
        std::string known;
        for (const std::string& n : names) known += (known.empty() ? "" : ", ") + n;
        fail(at(path, it.key()), "unknown key (allowed keys: " + known + ")");
      }
  }

  //! Required field
  const json& field(const json& j, const std::string& key, const std::string& path)
  {
    if (!j.contains(key))
      fail(at(path, key), "required field is missing");
    return j.at(key);
  }

  double number(const json& v, const std::string& path)
  {
    if (!v.is_number())
      fail(path, "expected a number");
    double d = v.get<double>();
    if (!std::isfinite(d))
      fail(path, "expected a finite number");
    return d;
  }

  double opt_number(const json& j, const std::string& key, double def, const std::string& path)
  {
    return j.contains(key) ? number(j.at(key), at(path, key)) : def;
  }

  long long integer(const json& v, const std::string& path)
  {
    if (!v.is_number_integer())
      fail(path, "expected an integer");
    if (v.is_number_unsigned() && v.get<unsigned long long>() > static_cast<unsigned long long>(std::numeric_limits<int>::max()))
      fail(path, "integer is too large");
    long long x = v.get<long long>();
    if (x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max())
      fail(path, "integer is too large");
    return x;
  }

  int opt_integer(const json& j, const std::string& key, int def, const std::string& path)
  {
    return j.contains(key) ? static_cast<int>(integer(j.at(key), at(path, key))) : def;
  }

  bool opt_bool(const json& j, const std::string& key, bool def, const std::string& path)
  {
    if (!j.contains(key)) return def;
    if (!j.at(key).is_boolean())
      fail(at(path, key), "expected true or false");
    return j.at(key).get<bool>();
  }

  std::vector<double> vector3(const json& v, const std::string& path)
  {
    if (!v.is_array() || v.size() != 3)
      fail(path, "expected an array of three numbers");
    return {number(v[0], at(path, 0)), number(v[1], at(path, 1)), number(v[2], at(path, 2))};
  }

  std::vector<double> opt_vector3(const json& j, const std::string& key, std::vector<double> def, const std::string& path)
  {
    return j.contains(key) ? vector3(j.at(key), at(path, key)) : def;
  }

  //! Ids of n records have to be 0, 1, ..., n-1 (in any order). \return position of each id in the array.
  std::vector<std::size_t> record_order(const json& records, const std::string& path)
  {
    std::vector<std::size_t> position(records.size(), records.size());
    for (std::size_t k = 0; k < records.size(); k++)
    {
      if (!records[k].is_object())
        fail(at(path, k), "expected an object");
      long long id = integer(field(records[k], "id", at(path, k)), at(at(path, k), "id"));
      if (id < 0 || id >= static_cast<long long>(records.size()))
        fail(at(at(path, k), "id"), "ids have to be 0, 1, ..., " + std::to_string(records.size() - 1) + " (got " + std::to_string(id) + ")");
      if (position[id] != records.size())
        fail(at(at(path, k), "id"), "duplicate id " + std::to_string(id));
      position[id] = k;
    }
    return position;
  }

  //! Particle indices of a bond or an angle
  std::vector<int> member_particles(const json& j, std::size_t n, std::size_t n_particles, const std::string& path)
  {
    if (!j.is_array() || j.size() != n)
      fail(path, "expected an array of " + std::to_string(n) + " particle ids");
    std::vector<int> ids;
    for (std::size_t k = 0; k < n; k++)
    {
      long long id = integer(j[k], at(path, k));
      if (id < 0 || id >= static_cast<long long>(n_particles))
        fail(at(path, k), "there is no particle with id " + std::to_string(id));
      if (std::find(ids.begin(), ids.end(), id) != ids.end())
        fail(path, "a particle appears more than once");
      ids.push_back(static_cast<int>(id));
    }
    return ids;
  }

  //! Read the number of types given in num_types (if present) and check that it covers all types used
  int number_of_types(const json& doc, const std::string& key, int largest)
  {
    if (!doc.contains("num_types") || !doc.at("num_types").contains(key))
      return largest;
    std::string path = "num_types." + key;
    long long n = integer(doc.at("num_types").at(key), path);
    if (n < largest)
      fail(path, "is smaller than the largest type present (" + std::to_string(largest) + ")");
    if (n < 1)
      fail(path, "has to be positive");
    return static_cast<int>(n);
  }

  void read_particles(const json& doc, Configuration& conf)
  {
    const std::string path = "particles";
    const json& records = field(doc, "particles", "");
    if (!records.is_array())
      fail(path, "expected an array");
    if (records.empty())
      fail(path, "at least one particle is required");
    std::vector<std::size_t> position = record_order(records, path);
    double lo[3] = {-0.5*conf.Lx, -0.5*conf.Ly, -0.5*conf.Lz};
    double hi[3] = { 0.5*conf.Lx,  0.5*conf.Ly,  0.5*conf.Lz};
    std::size_t with_molecule = 0;
    int largest_type = 0;
    for (std::size_t id = 0; id < records.size(); id++)
    {
      const json& x = records[position[id]];
      const std::string p_path = at(path, position[id]);
      check_keys(x, {"id", "type", "r", "radius", "v", "n", "normal", "omega", "length", "image", "parent",
                     "mass", "molecule", "A0", "default_A0", "age", "boundary", "in_tissue", "q", "shape"}, p_path);
      int type = opt_integer(x, "type", 1, p_path);
      if (type < 1)
        fail(at(p_path, "type"), "particle types have to be positive integers");
      largest_type = std::max(largest_type, type);
      double radius = opt_number(x, "radius", 1.0, p_path);
      if (radius <= 0.0)
        fail(at(p_path, "radius"), "has to be positive");
      Particle p(static_cast<int>(id), type, radius);
      p.set_flag(static_cast<int>(id));

      std::vector<double> r = vector3(field(x, "r", p_path), at(p_path, "r"));
      for (int c = 0; c < 3; c++)
        if (r[c] < lo[c] || r[c] > hi[c])
          fail(at(p_path, "r"), "particle is outside the box");
      p.x = r[0];  p.y = r[1];  p.z = r[2];
      std::vector<double> v = opt_vector3(x, "v", {0.0, 0.0, 0.0}, p_path);
      p.vx = v[0];  p.vy = v[1];  p.vz = v[2];
      std::vector<double> n = opt_vector3(x, "n", {1.0, 0.0, 0.0}, p_path);
      p.nx = n[0];  p.ny = n[1];  p.nz = n[2];
      // Orientation of rigid particles: quaternion (scalar first). Without it, the body x axis is along n.
      if (x.contains("q"))
      {
        const json& qj = x.at("q");
        const std::string q_path = at(p_path, "q");
        if (!qj.is_array() || qj.size() != 4)
          fail(q_path, "expected an array of four numbers (quaternion w, x, y, z)");
        samos::Quaternion q(number(qj[0], at(q_path, 0)), number(qj[1], at(q_path, 1)), number(qj[2], at(q_path, 2)), number(qj[3], at(q_path, 3)));
        if (q.norm() < 1e-8)
          fail(q_path, "quaternion has zero length");
        p.q = q.normalised();
        if (!x.contains("n"))
        {
          double ex[3] = {1.0, 0.0, 0.0};
          p.director_from_orientation(ex);
        }
      }
      else
        p.orientation_from_director();
      if (x.contains("shape"))
      {
        std::vector<double> sh = vector3(x.at("shape"), at(p_path, "shape"));
        for (int c = 0; c < 3; c++)
          if (sh[c] <= 0.0)
            fail(at(at(p_path, "shape"), c), "semi-axes have to be positive");
        p.set_shape(sh[0], sh[1], sh[2]);
      }
      std::vector<double> N = opt_vector3(x, "normal", {0.0, 0.0, 0.0}, p_path);
      p.Nx = N[0];  p.Ny = N[1];  p.Nz = N[2];
      p.omega = opt_number(x, "omega", 0.0, p_path);
      double length = opt_number(x, "length", 1.0, p_path);
      if (length <= 0.0)
        fail(at(p_path, "length"), "has to be positive");
      p.set_length(length);
      if (x.contains("image"))
      {
        const json& im = x.at("image");
        if (!im.is_array() || im.size() != 3)
          fail(at(p_path, "image"), "expected an array of three integers");
        p.ix = static_cast<int>(integer(im[0], at(at(p_path, "image"), 0)));
        p.iy = static_cast<int>(integer(im[1], at(at(p_path, "image"), 1)));
        p.iz = static_cast<int>(integer(im[2], at(at(p_path, "image"), 2)));
      }
      else
      {
        p.ix = 0;  p.iy = 0;  p.iz = 0;
      }
      int parent = opt_integer(x, "parent", -1, p_path);
      if (parent < -1)
        fail(at(p_path, "parent"), "has to be a particle id or -1");
      p.set_parent(parent);
      p.mass = opt_number(x, "mass", 1.0, p_path);
      if (p.mass <= 0.0)
        fail(at(p_path, "mass"), "has to be positive");
      if (x.contains("molecule"))
      {
        p.molecule = static_cast<int>(integer(x.at("molecule"), at(p_path, "molecule")));
        if (p.molecule < 0)
          fail(at(p_path, "molecule"), "molecule ids have to be non-negative");
        with_molecule++;
      }
      if (x.contains("A0"))
      {
        p.A0 = number(x.at("A0"), at(p_path, "A0"));
        if (p.A0 < 0.0)
          fail(at(p_path, "A0"), "has to be non-negative");
      }
      double default_A0 = opt_number(x, "default_A0", p.A0, p_path);
      if (default_A0 < 0.0)
        fail(at(p_path, "default_A0"), "has to be non-negative");
      p.set_default_area(default_A0);
      p.age = opt_number(x, "age", 0.0, p_path);
      bool has_boundary = x.contains("boundary");
      p.boundary = opt_bool(x, "boundary", false, p_path);
      p.in_tissue = opt_bool(x, "in_tissue", has_boundary, p_path);
      if (has_boundary || x.contains("in_tissue"))
        conf.tissue = true;
      conf.particles.push_back(p);
    }
    // Molecules: all or no particles, ids 0, 1, ..., M-1
    if (with_molecule != 0 && with_molecule != records.size())
      fail(path, "either all or no particles have to have a molecule id");
    if (with_molecule > 0)
    {
      std::set<int> molecules;
      for (const Particle& p : conf.particles) molecules.insert(p.molecule);
      if (*molecules.rbegin() != static_cast<int>(molecules.size()) - 1)
        fail(path, "molecule ids have to be 0, 1, ..., M-1");
      conf.has_molecules = true;
    }
    conf.n_types = number_of_types(doc, "particles", largest_type);
  }

  //! Read bonds (n = 2) or angles (n = 3)
  void read_bonded(const json& doc, const std::string& key, std::size_t n, Configuration& conf)
  {
    const json& records = doc.at(key);
    if (!records.is_array())
      fail(key, "expected an array");
    std::vector<std::size_t> position = record_order(records, key);
    int largest_type = 0;
    for (std::size_t id = 0; id < records.size(); id++)
    {
      const json& x = records[position[id]];
      const std::string b_path = at(key, position[id]);
      check_keys(x, {"id", "type", "particles", "exclude"}, b_path);
      int type = opt_integer(x, "type", 1, b_path);
      if (type < 1)
        fail(at(b_path, "type"), "types have to be positive integers");
      largest_type = std::max(largest_type, type);
      std::vector<int> m = member_particles(field(x, "particles", b_path), n, conf.particles.size(), at(b_path, "particles"));
      bool exclude = opt_bool(x, "exclude", true, b_path);
      if (n == 2)
      {
        conf.bonds.push_back(Bond(static_cast<int>(id), type, m[0], m[1]));
        conf.bond_exclude.push_back(exclude);
      }
      else
      {
        conf.angles.push_back(Angle(static_cast<int>(id), type, m[0], m[1], m[2]));
        conf.angle_exclude.push_back(exclude);
      }
    }
    if (n == 2)
    {
      conf.has_bonds = true;
      conf.n_bond_types = number_of_types(doc, "bonds", largest_type);
    }
    else
    {
      conf.has_angles = true;
      conf.n_angle_types = number_of_types(doc, "angles", largest_type);
    }
  }

  void read_boundary_neighbours(const json& doc, Configuration& conf)
  {
    const std::string path = "boundary_neighbours";
    const json& pairs = doc.at(path);
    if (!pairs.is_array())
      fail(path, "expected an array of pairs of particle ids");
    std::set<std::pair<int,int> > seen;
    for (std::size_t k = 0; k < pairs.size(); k++)
    {
      std::vector<int> m = member_particles(pairs[k], 2, conf.particles.size(), at(path, k));
      for (int i : m)
        if (!conf.particles[i].boundary)
          fail(at(path, k), "particle " + std::to_string(i) + " is not a boundary particle");
      if (!seen.insert(std::make_pair(std::min(m[0], m[1]), std::max(m[0], m[1]))).second)
        fail(at(path, k), "pair appears more than once");
      conf.boundary_neighbours.push_back(std::make_pair(m[0], m[1]));
    }
    conf.has_boundary_neighbours = true;
  }

  //! Serialise an array of records with one record per line
  void write_records(std::ostream& out, const std::string& key, const std::vector<ojson>& records, bool last)
  {
    out << "  \"" << key << "\": [";
    for (std::size_t k = 0; k < records.size(); k++)
      out << (k == 0 ? "\n    " : ",\n    ") << records[k].dump();
    out << (records.empty() ? "]" : "\n  ]") << (last ? "\n" : ",\n");
  }
}

Configuration parse_configuration(const std::string& text, const std::string& source)
{
  json doc = strict_parse(text, source);
  try
  {
    check_keys(doc, {"format", "schema_version", "box", "num_types", "particles", "bonds", "angles",
                     "boundary_neighbours", "metadata"}, "");
    const json& format = field(doc, "format", "");
    if (!format.is_string() || format.get<std::string>() != CONFIGURATION_FORMAT)
      fail("format", "expected \"" + CONFIGURATION_FORMAT + "\"");
    long long version = integer(field(doc, "schema_version", ""), "schema_version");
    if (version > CONFIGURATION_SCHEMA_VERSION)
      fail("schema_version", "version " + std::to_string(version) + " is newer than the supported version " +
                             std::to_string(CONFIGURATION_SCHEMA_VERSION) + "; please update SAMoS");
    if (version < 1)
      fail("schema_version", "unsupported version " + std::to_string(version));

    Configuration conf;
    const json& box = field(doc, "box", "");
    check_keys(box, {"lengths", "periodic"}, "box");
    std::vector<double> L = vector3(field(box, "lengths", "box"), "box.lengths");
    for (int c = 0; c < 3; c++)
      if (L[c] <= 0.0)
        fail(at("box.lengths", c), "box lengths have to be positive");
    conf.Lx = L[0];  conf.Ly = L[1];  conf.Lz = L[2];
    conf.periodic = opt_bool(box, "periodic", false, "box");

    if (doc.contains("num_types"))
      check_keys(doc.at("num_types"), {"particles", "bonds", "angles"}, "num_types");
    read_particles(doc, conf);
    if (doc.contains("bonds"))
      read_bonded(doc, "bonds", 2, conf);
    if (doc.contains("angles"))
      read_bonded(doc, "angles", 3, conf);
    // New bond and angle types may appear during a simulation even if there are none initially
    if (!conf.has_bonds)
      conf.n_bond_types = number_of_types(doc, "bonds", 0);
    if (!conf.has_angles)
      conf.n_angle_types = number_of_types(doc, "angles", 0);
    if (doc.contains("boundary_neighbours"))
      read_boundary_neighbours(doc, conf);
    if (doc.contains("metadata"))
    {
      if (!doc.at("metadata").is_object())
        fail("metadata", "expected an object");
      conf.metadata = doc.at("metadata").dump();
    }
    return conf;
  }
  catch (json::exception& e)
  {
    throw std::runtime_error("JSON configuration " + source + ": " + e.what());
  }
}

Configuration read_configuration(const std::string& filename)
{
  std::ifstream in(filename);
  if (!in)
    throw std::runtime_error("Problem opening JSON configuration file " + filename);
  std::stringstream text;
  text << in.rdbuf();
  try
  {
    return parse_configuration(text.str(), filename);
  }
  catch (std::runtime_error& e)
  {
    // Make sure the file name appears in the message
    std::string what = e.what();
    if (what.find(filename) == std::string::npos)
      what = "In " + filename + ": " + what;
    throw std::runtime_error(what);
  }
}

std::string configuration_json(System& sys, const std::string& metadata)
{
  json meta;
  try
  {
    meta = json::parse(metadata);
  }
  catch (json::exception& e)
  {
    throw std::runtime_error(std::string("JSON configuration: metadata is not valid JSON: ") + e.what());
  }
  if (!meta.is_object())
    throw std::runtime_error("JSON configuration: metadata has to be a JSON object.");

  BoxPtr box = sys.get_box();
  bool tissue = sys.has_group("tissue");

  // Molecule ids are written as 0, 1, ..., M-1
  std::map<int,int> molecule_id;
  for (int i = 0; i < sys.size(); i++)
    molecule_id.emplace(sys.get_particle(i).molecule, 0);
  int m = 0;
  for (auto& mol : molecule_id) mol.second = m++;

  int largest_type = 0;
  std::vector<ojson> particles;
  for (int i = 0; i < sys.size(); i++)
  {
    Particle& p = sys.get_particle(i);
    if (p.get_id() != i)
      throw std::runtime_error("JSON configuration: particle ids are not consecutive (particle " + std::to_string(i) +
                               " has id " + std::to_string(p.get_id()) + ").");
    largest_type = std::max(largest_type, p.get_type());
    ojson x;
    x["id"] = i;
    x["type"] = p.get_type();
    x["r"] = {p.x, p.y, p.z};
    x["radius"] = p.get_radius();
    x["v"] = {p.vx, p.vy, p.vz};
    x["n"] = {p.nx, p.ny, p.nz};
    x["normal"] = {p.Nx, p.Ny, p.Nz};
    x["omega"] = p.omega;
    x["length"] = p.get_length();
    x["image"] = {p.ix, p.iy, p.iz};
    x["parent"] = p.get_parent();
    x["mass"] = p.mass;
    x["molecule"] = molecule_id[p.molecule];
    x["A0"] = p.A0;
    if (p.get_A0() != p.A0)
      x["default_A0"] = p.get_A0();
    x["age"] = p.age;
    if (p.is_ellipsoid())
    {
      double a, b, c;
      p.get_shape(a, b, c);
      x["shape"] = {a, b, c};
      x["q"] = {p.q.w, p.q.x, p.q.y, p.q.z};
    }
    if (tissue)
    {
      x["boundary"] = p.boundary;
      x["in_tissue"] = p.in_tissue;
    }
    particles.push_back(x);
  }

  // Exclusions are reconstructed from bonds and angles: a bond excludes its pair if the pair is
  // excluded, an angle excludes its particles if all three pairs are excluded.
  auto excluded = [&](int i, int j) { return sys.has_exclusions() && sys.in_exclusion(i, j); };
  int largest_bond_type = 0, largest_angle_type = 0;
  std::vector<ojson> bonds, angles;
  for (int b = 0; b < sys.num_bonds(); b++)
  {
    Bond& bond = sys.get_bond(b);
    largest_bond_type = std::max(largest_bond_type, bond.type);
    ojson x;
    x["id"] = b;
    x["type"] = bond.type;
    x["particles"] = {bond.i, bond.j};
    x["exclude"] = excluded(bond.i, bond.j);
    bonds.push_back(x);
  }
  for (int a = 0; a < sys.num_angles(); a++)
  {
    Angle& angle = sys.get_angle(a);
    largest_angle_type = std::max(largest_angle_type, angle.type);
    ojson x;
    x["id"] = a;
    x["type"] = angle.type;
    x["particles"] = {angle.i, angle.j, angle.k};
    x["exclude"] = excluded(angle.i, angle.j) && excluded(angle.j, angle.k) && excluded(angle.i, angle.k);
    angles.push_back(x);
  }
  std::vector<ojson> boundary_neighbours;
  if (sys.has_boundary_neighbours())
  {
    std::set<std::pair<int,int> > pairs;
    for (int i = 0; i < sys.size(); i++)
      for (int j : sys.get_particle(i).boundary_neigh)
        pairs.insert(std::make_pair(std::min(i, j), std::max(i, j)));
    for (const auto& pr : pairs)
      boundary_neighbours.push_back(ojson::array({pr.first, pr.second}));
  }

  ojson box_json;
  box_json["lengths"] = {box->Lx, box->Ly, box->Lz};
  box_json["periodic"] = sys.get_periodic();
  ojson num_types;
  num_types["particles"] = std::max(sys.get_ntypes(), largest_type);
  if (sys.num_bonds() > 0 || sys.get_n_bond_types() > 0)
    num_types["bonds"] = std::max(sys.get_n_bond_types(), largest_bond_type);
  if (sys.num_angles() > 0 || sys.get_n_angle_types() > 0)
    num_types["angles"] = std::max(sys.get_n_angle_types(), largest_angle_type);

  std::ostringstream out;
  out << "{\n"
      << "  \"format\": " << ojson(CONFIGURATION_FORMAT).dump() << ",\n"
      << "  \"schema_version\": " << CONFIGURATION_SCHEMA_VERSION << ",\n"
      << "  \"box\": " << box_json.dump() << ",\n"
      << "  \"num_types\": " << num_types.dump() << ",\n";
  bool has_bonds = sys.num_bonds() > 0, has_angles = sys.num_angles() > 0, has_bn = sys.has_boundary_neighbours();
  write_records(out, "particles", particles, false);
  if (has_bonds) write_records(out, "bonds", bonds, false);
  if (has_angles) write_records(out, "angles", angles, false);
  if (has_bn) write_records(out, "boundary_neighbours", boundary_neighbours, false);
  out << "  \"metadata\": " << meta.dump() << "\n}\n";
  return out.str();
}

void write_configuration(System& sys, const std::string& filename, const std::string& metadata)
{
  std::string text = configuration_json(sys, metadata);
  // Write to a temporary file and move it in place, so an interrupted run never leaves a partial file
  std::string tmp = filename + ".tmp";
  {
    std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
    if (!out)
      throw std::runtime_error("Cannot open JSON configuration file " + tmp + " for writing.");
    out << text;
    out.close();
    if (!out)
    {
      std::remove(tmp.c_str());
      throw std::runtime_error("Failed writing JSON configuration file " + tmp + ".");
    }
  }
  if (std::rename(tmp.c_str(), filename.c_str()) != 0)
  {
    std::remove(tmp.c_str());
    throw std::runtime_error("Cannot write JSON configuration file " + filename + ".");
  }
}

}  // namespace samos
