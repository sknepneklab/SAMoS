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
 * \file bind_core.cpp
 * \brief Python bindings for Messenger, Box, Particle, System and NeighbourList.
 */

#include "bind_common.hpp"

namespace
{

//! True if a file name has the .json extension (any case)
bool is_json_file(const std::string& file)
{
  if (file.size() < 5) return false;
  std::string ext = file.substr(file.size() - 5);
  for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return ext == ".json";
}

//! Serialise a Python dict (or None) as a JSON object 
std::string metadata_json(nb::handle metadata)
{
  if (metadata.is_none()) return "{}";
  if (!nb::isinstance<nb::dict>(metadata))
    throw std::invalid_argument("metadata has to be a dict.");
  return nb::cast<std::string>(nb::module_::import_("json").attr("dumps")(metadata));
}

using Vec3Array = nb::ndarray<nb::numpy, double, nb::ndim<2>>;
using InVec3Array = nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

template <typename Getter>
Vec3Array get_vec3(System& sys, Getter get)
{
  size_t n = static_cast<size_t>(sys.size());
  double* data = new double[3 * n];
  for (size_t i = 0; i < n; i++)
    get(sys.get_particle(static_cast<int>(i)), data + 3 * i);
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  return Vec3Array(data, {n, 3}, owner);
}

template <typename Setter>
void set_vec3(System& sys, InVec3Array a, Setter set)
{
  size_t n = static_cast<size_t>(sys.size());
  if (a.shape(0) != n || a.shape(1) != 3)
    throw std::invalid_argument("Expected an array of shape (" + std::to_string(n) + ", 3).");
  for (size_t i = 0; i < n; i++)
    set(sys.get_particle(static_cast<int>(i)), a.data() + 3 * i);
}

template <typename T, typename Getter>
nb::ndarray<nb::numpy, T, nb::ndim<1>> get_scalar(System& sys, Getter get)
{
  size_t n = static_cast<size_t>(sys.size());
  T* data = new T[n];
  for (size_t i = 0; i < n; i++)
    data[i] = get(sys.get_particle(static_cast<int>(i)));
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<T*>(p); });
  return nb::ndarray<nb::numpy, T, nb::ndim<1>>(data, {n}, owner);
}

} // namespace

void export_core(nb::module_& m)
{
  // ------------------------------------------------------------------ Messenger
  nb::class_<Messenger> messenger(m, "Messenger",
    "Collects log messages (and optionally the simulation configuration).");
  nb::enum_<Messenger::MSG_TYPE>(messenger, "Level")
    .value("INFO", Messenger::INFO)
    .value("WARNING", Messenger::WARNING)
    .value("ERROR", Messenger::ERROR);
  messenger
    .def(nb::new_([](const std::string& name) { return std::make_shared<Messenger>(name); }),
         "file"_a = "messages.msg", "Send messages to `file` (\"terminal\" prints them).")
    .def("add_config_file", &Messenger::add_config_file, "name"_a, "type"_a = "json",
         "Record the simulation set-up in `name.<type>` (json, xml or info) when the messenger is destroyed.")
    .def("write_config", &Messenger::write_config, "key"_a, "value"_a)
    .def("msg", [](Messenger& self, const std::string& text, Messenger::MSG_TYPE level) { self.msg(level, text); },
         "text"_a, "level"_a = Messenger::INFO);

  // ------------------------------------------------------------------------ Box
  nb::class_<Box>(m, "Box", "Simulation box centred at the origin.")
    .def(nb::new_([](double lx, double ly, double lz) { return std::make_shared<Box>(lx, ly, lz); }),
         "lx"_a = DEFAULT_LX, "ly"_a = DEFAULT_LY, "lz"_a = DEFAULT_LZ)
    .def_ro("lx", &Box::Lx).def_ro("ly", &Box::Ly).def_ro("lz", &Box::Lz)
    .def_ro("xlo", &Box::xlo).def_ro("xhi", &Box::xhi)
    .def_ro("ylo", &Box::ylo).def_ro("yhi", &Box::yhi)
    .def_ro("zlo", &Box::zlo).def_ro("zhi", &Box::zhi)
    .def("__repr__", [](const Box& b) { return "Box(" + lexical_cast<std::string>(b.Lx) + ", " + lexical_cast<std::string>(b.Ly) + ", " + lexical_cast<std::string>(b.Lz) + ")"; });

  // ------------------------------------------------------------------- Particle
  nb::class_<Particle>(m, "Particle")
    .def_prop_ro("id", &Particle::get_id)
    .def_prop_ro("type", &Particle::get_type)
    .def_prop_ro("radius", &Particle::get_radius)
    .def_prop_ro("length", &Particle::get_length)
    .def_prop_ro("parent", &Particle::get_parent)
    .def_rw("x", &Particle::x).def_rw("y", &Particle::y).def_rw("z", &Particle::z)
    .def_rw("vx", &Particle::vx).def_rw("vy", &Particle::vy).def_rw("vz", &Particle::vz)
    .def_rw("fx", &Particle::fx).def_rw("fy", &Particle::fy).def_rw("fz", &Particle::fz)
    .def_rw("nx", &Particle::nx).def_rw("ny", &Particle::ny).def_rw("nz", &Particle::nz)
    .def_rw("Nx", &Particle::Nx).def_rw("Ny", &Particle::Ny).def_rw("Nz", &Particle::Nz)
    .def_rw("omega", &Particle::omega)
    .def_prop_rw("q",
         [](Particle& p) { return std::make_tuple(p.q.w, p.q.x, p.q.y, p.q.z); },
         [](Particle& p, std::tuple<double, double, double, double> q)
         {
           samos::Quaternion r(std::get<0>(q), std::get<1>(q), std::get<2>(q), std::get<3>(q));
           if (r.norm() < 1e-8) throw std::invalid_argument("The quaternion has zero length.");
           p.q = r.normalised();
         },
         "Orientation of the body frame as a unit quaternion (w, x, y, z); rotates body-frame vectors into the lab frame.")
    .def_prop_rw("shape",
         [](Particle& p) { double a, b, c; p.get_shape(a, b, c); return std::make_tuple(a, b, c); },
         [](Particle& p, std::tuple<double, double, double> s)
         {
           if (std::get<0>(s) <= 0.0 || std::get<1>(s) <= 0.0 || std::get<2>(s) <= 0.0)
             throw std::invalid_argument("Semi-axes of an ellipsoid have to be positive.");
           p.set_shape(std::get<0>(s), std::get<1>(s), std::get<2>(s));
         },
         "Semi-axes (a, b, c) along the body axes. Setting them makes the particle an ellipsoid; "
         "for other particles all three are equal to the radius.")
    .def_prop_ro("is_ellipsoid", &Particle::is_ellipsoid)
    .def("axis", [](Particle& p, int k)
         {
           if (k < 0 || k > 2) throw std::invalid_argument("Body axis has to be 0 (x), 1 (y) or 2 (z).");
           double a[3];
           p.q.axis(k, a);
           return std::make_tuple(a[0], a[1], a[2]);
         }, "k"_a, "Body axis k (0, 1, 2 for x, y, z) in the lab frame.")
    .def_rw("age", &Particle::age)
    .def_rw("A0", &Particle::A0)
    .def_prop_ro("stress", [](Particle& p) {
        double* d = new double[9]{p.s_xx, p.s_xy, p.s_xz, p.s_yx, p.s_yy, p.s_yz, p.s_zx, p.s_zy, p.s_zz};
        nb::capsule owner(d, [](void* q) noexcept { delete[] static_cast<double*>(q); });
        return nb::ndarray<nb::numpy, double, nb::ndim<2>>(d, {3, 3}, owner); }, nb::rv_policy::move,
        "Stress tensor of the particle (e.g., cell stress in tissue simulations with compute_stress) as a 3x3 array.")
    .def_rw("mass", &Particle::mass)
    .def_rw("molecule", &Particle::molecule)
    .def_rw("boundary", &Particle::boundary)
    .def_rw("in_tissue", &Particle::in_tissue)
    .def_ro("groups", &Particle::groups)
    .def_ro("bonds", &Particle::bonds)
    .def_ro("angles", &Particle::angles)
    .def("__repr__", [](const Particle& p)
         {
           return "Particle(id=" + lexical_cast<std::string>(p.get_id()) + ", type=" + lexical_cast<std::string>(p.get_type()) +
                  ", r=(" + lexical_cast<std::string>(p.x) + ", " + lexical_cast<std::string>(p.y) + ", " + lexical_cast<std::string>(p.z) + "))";
         });

  // --------------------------------------------------------------------- System
  // ------------------------------------------------------------------- Mesh
  nb::class_<Mesh>(m, "Mesh",
      "Cell mesh of a tissue simulation (read-only view). Vertices are cell centres (particles), "
      "faces are triangles of the (Delaunay) triangulation and cells are the dual polygons. "
      "Obtain it through System.mesh.")
    .def_prop_ro("size", &Mesh::size, "Number of vertices.")
    .def_prop_ro("num_edges", [](Mesh& mesh) { return mesh.nedges() / 2; }, "Number of (undirected) edges.")
    .def_prop_ro("num_faces", [](Mesh& mesh) {
        int n = 0;
        for (Face& f : mesh.get_faces()) if (!f.is_hole) n++;
        return n; }, "Number of faces that are not holes.")
    .def_prop_ro("periodic", &Mesh::periodic)
    .def_prop_ro("areas", [](Mesh& mesh) {
        size_t n = mesh.size();
        double* d = new double[n];
        for (size_t i = 0; i < n; i++) d[i] = mesh.get_vertices()[i].attached ? mesh.get_vertices()[i].area : 0.0;
        nb::capsule owner(d, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        return nb::ndarray<nb::numpy, double, nb::ndim<1>>(d, {n}, owner); }, nb::rv_policy::move,
        "Cell (dual polygon) areas.")
    .def_prop_ro("perimeters", [](Mesh& mesh) {
        size_t n = mesh.size();
        double* d = new double[n];
        for (size_t i = 0; i < n; i++) d[i] = mesh.get_vertices()[i].attached ? mesh.get_vertices()[i].perim : 0.0;
        nb::capsule owner(d, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        return nb::ndarray<nb::numpy, double, nb::ndim<1>>(d, {n}, owner); }, nb::rv_policy::move,
        "Cell (dual polygon) perimeters.")
    .def_prop_ro("boundary", [](Mesh& mesh) {
        std::vector<bool> b;
        for (Vertex& v : mesh.get_vertices()) b.push_back(v.boundary);
        return b; }, "Boundary flag of each vertex.")
    .def("neighbours", [](Mesh& mesh, int i) {
        if (i < 0 || i >= mesh.size()) throw nb::index_error("Vertex index out of range.");
        return mesh.get_vertices()[i].neigh; }, "i"_a, "Neighbours of vertex i in counterclockwise order.")
    .def("junction_neighbours", [](Mesh& mesh, int i) {
        if (i < 0 || i >= mesh.size()) throw nb::index_error("Vertex index out of range.");
        return mesh.get_vertices()[i].dual_neighbour_map; }, "i"_a,
        "For each corner k of the cell polygon of vertex i, the neighbour across the junction between corners k-1 and k (-1 if none).")
    .def("cell_polygon", [](Mesh& mesh, int i) {
        if (i < 0 || i >= mesh.size()) throw nb::index_error("Vertex index out of range.");
        std::vector<Vector3d> c = mesh.dual_polygon(i);
        size_t n = c.size();
        double* d = new double[3 * n];
        for (size_t k = 0; k < n; k++) { d[3*k] = c[k].x; d[3*k+1] = c[k].y; d[3*k+2] = c[k].z; }
        nb::capsule owner(d, [](void* p) noexcept { delete[] static_cast<double*>(p); });
        return Vec3Array(d, {n, 3}, owner); }, "i"_a, nb::rv_policy::move,
        "Corners of the cell polygon of vertex i (counterclockwise, unwrapped next to the cell centre).")
    .def_prop_ro("triangles", [](Mesh& mesh) {
        std::vector<int> t;
        for (Face& f : mesh.get_faces())
          if (!f.is_hole && f.n_sides == 3)
            t.insert(t.end(), f.vertices.begin(), f.vertices.end());
        size_t n = t.size() / 3;
        int* d = new int[t.size()];
        std::copy(t.begin(), t.end(), d);
        nb::capsule owner(d, [](void* p) noexcept { delete[] static_cast<int*>(p); });
        return nb::ndarray<nb::numpy, int, nb::ndim<2>>(d, {n, 3}, owner); }, nb::rv_policy::move,
        "Triangular faces as an (n, 3) array of vertex indices.");

  // ----------------------------------------------------------------- System
  nb::class_<System>(m, "System", "Particles, bonds, angles, groups and the simulation box.")
    .def(nb::new_([](const std::string& file, BoxPtr box, MessengerPtr msg, std::optional<bool> periodic)
         {
           if (!msg) msg = std::make_shared<Messenger>("messages.msg");
           SystemPtr sys;
           if (is_json_file(file))
           {
             if (box || periodic.has_value())
               throw std::invalid_argument("The box and periodic boundary conditions are read from the JSON configuration " + file +
                                           ". Do not pass `box` or `periodic`.");
             sys = std::make_shared<System>(samos::read_configuration(file), msg, file);
           }
           else
           {
             if (!box) throw std::invalid_argument("A Box is required for input files in the legacy (text) format.");
             sys = std::make_shared<System>(file, msg, box);
             sys->set_periodic(periodic.value_or(false));
           }
           msg->msg(Messenger::INFO, "Finished reading system coordinates from " + file + ".");
           return sys;
         }),
         "input"_a, "box"_a.none() = nb::none(), "messenger"_a.none() = nb::none(), "periodic"_a.none() = nb::none(),
         "System(input, box=None, messenger=None, periodic=None)\n\n"
         "Read the initial configuration from `input`. A JSON configuration (*.json) contains the box, particles, bonds,\n"
         "angles and tissue boundary, e.g. System('cells.json', messenger=msg). Files in the legacy text format need\n"
         "a box: System('particles.dat', samos.Box(10, 10, 10), msg, periodic=True); bonds, angles and the tissue\n"
         "boundary are then read with read_bonds, read_angles and read_cell_boundary.\n"
         "Messages go to `messenger` (default: a new Messenger('messages.msg')).")
    .def("to_json", [](System& s, nb::handle metadata) { return samos::configuration_json(s, metadata_json(metadata)); },
         "metadata"_a.none() = nb::none(),
         "The current state of the system as a JSON configuration (string). `metadata` is a dict stored with it.")
    .def("write_configuration", [](System& s, const std::string& file, nb::handle metadata)
         { samos::write_configuration(s, file, metadata_json(metadata)); },
         "file"_a, "metadata"_a.none() = nb::none(),
         "Write the current state of the system into a JSON configuration file (e.g., to restart a simulation).")
    .def("read_bonds", &System::read_bonds, "file"_a)
    .def("read_angles", &System::read_angles, "file"_a)
    .def("read_cell_boundary", &System::read_boundary_neighbours, "file"_a,
         "Read the boundary connectivity used by cell (tissue) models.")
    .def("add_group", [](System& s, const std::string& name, nb::handle params, nb::kwargs kw)
         {
           if (name == "boundary" || name == "tissue")
             throw std::invalid_argument("Groups \"tissue\" and \"boundary\" are reserved and cannot be used.");
           pairs_type p = to_params(params, kw);
           s.make_group(name, p);
           s.get_messenger()->msg(Messenger::INFO, "Adding group " + name + ".");
         },
         "name"_a, "params"_a = nb::none(), "kwargs"_a,
         "Define a particle group, e.g. add_group('active', type=1).")
    .def("zero_momentum", &System::zero_cm_momentum, "group"_a = "all")
    .def("set_ntypes", [](System& s, int n) { s.get_messenger()->write_config("ntypes", lexical_cast<std::string>(n)); }, "ntypes"_a,
         "Record the number of particle types in the configuration file.")
    .def("__len__", &System::size)
    .def("__getitem__", [](System& s, int i) -> Particle&
         {
           if (i < 0) i += s.size();
           if (i < 0 || i >= s.size()) throw nb::index_error();
           return s.get_particle(i);
         }, nb::rv_policy::reference_internal)
    .def("get_particle", [](System& s, int i) -> Particle& { return s.get_particle(i); }, nb::rv_policy::reference_internal)
    .def_prop_ro("size", &System::size)
    .def_prop_ro("num_bonds", &System::num_bonds)
    .def_prop_ro("num_angles", &System::num_angles)
    .def_prop_ro("ntypes", &System::get_ntypes)
    .def_prop_ro("box", &System::get_box)
    .def_prop_ro("mesh", &System::get_mesh, nb::rv_policy::reference_internal,
                 "Cell mesh (for tissue simulations with a triangulation).")
    .def_prop_ro("messenger", &System::get_messenger)
    .def_prop_rw("periodic", &System::get_periodic, &System::set_periodic)
    .def_prop_ro("dt", &System::get_integrator_step)
    .def_prop_ro("step", &System::get_step)
    .def("has_group", &System::has_group, "name"_a, "True if group `name` exists.")
    .def("compute_area", &System::compute_area)
    .def("reset_forces", &System::reset_forces, "Set forces (and the per-particle stress) of all particles to zero.")
    .def("reset_torques", &System::reset_torques, "Set torques of all particles to zero.")
    .def("update_mesh", &System::update_mesh,
         "Copy particle positions into the cell mesh, equiangulate it and recompute the dual (cell) geometry.")
    // bulk particle data as numpy arrays (copies; assign to write back)
    .def_prop_rw("positions",
         [](System& s) { return get_vec3(s, [](Particle& p, double* d) { d[0] = p.x; d[1] = p.y; d[2] = p.z; }); },
         [](System& s, InVec3Array a) { set_vec3(s, a, [](Particle& p, const double* d) { p.x = d[0]; p.y = d[1]; p.z = d[2]; }); },
         nb::for_getter(nb::rv_policy::move))
    .def_prop_rw("velocities",
         [](System& s) { return get_vec3(s, [](Particle& p, double* d) { d[0] = p.vx; d[1] = p.vy; d[2] = p.vz; }); },
         [](System& s, InVec3Array a) { set_vec3(s, a, [](Particle& p, const double* d) { p.vx = d[0]; p.vy = d[1]; p.vz = d[2]; }); },
         nb::for_getter(nb::rv_policy::move))
    .def_prop_rw("directors",
         [](System& s) { return get_vec3(s, [](Particle& p, double* d) { d[0] = p.nx; d[1] = p.ny; d[2] = p.nz; }); },
         [](System& s, InVec3Array a) { set_vec3(s, a, [](Particle& p, const double* d) { p.nx = d[0]; p.ny = d[1]; p.nz = d[2]; }); },
         nb::for_getter(nb::rv_policy::move))
    .def_prop_ro("forces", [](System& s) { return get_vec3(s, [](Particle& p, double* d) { d[0] = p.fx; d[1] = p.fy; d[2] = p.fz; }); },
                 nb::rv_policy::move)
    .def_prop_ro("torques", [](System& s) { return get_vec3(s, [](Particle& p, double* d) { d[0] = p.tau_x; d[1] = p.tau_y; d[2] = p.tau_z; }); },
                 nb::rv_policy::move, "Torques acting on the particles (N x 3 array).")
    .def_prop_ro("ids", [](System& s) { return get_scalar<int>(s, [](Particle& p) { return p.get_id(); }); }, nb::rv_policy::move)
    .def_prop_ro("types", [](System& s) { return get_scalar<int>(s, [](Particle& p) { return p.get_type(); }); }, nb::rv_policy::move)
    .def_prop_ro("radii", [](System& s) { return get_scalar<double>(s, [](Particle& p) { return p.get_radius(); }); }, nb::rv_policy::move)
    .def_prop_rw("orientations",
         [](System& s)
         {
           size_t n = static_cast<size_t>(s.size());
           double* data = new double[4 * n];
           for (size_t i = 0; i < n; i++)
           {
             samos::Quaternion& q = s.get_particle(static_cast<int>(i)).q;
             data[4*i] = q.w;  data[4*i+1] = q.x;  data[4*i+2] = q.y;  data[4*i+3] = q.z;
           }
           nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
           return nb::ndarray<nb::numpy, double, nb::ndim<2>>(data, {n, 4}, owner);
         },
         [](System& s, nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu> a)
         {
           if (a.shape(0) != static_cast<size_t>(s.size()) || a.shape(1) != 4)
             throw std::invalid_argument("Expected an array of shape (N, 4) of quaternions (w, x, y, z).");
           const double* d = a.data();
           for (int i = 0; i < s.size(); i++)
           {
             samos::Quaternion q(d[4*i], d[4*i+1], d[4*i+2], d[4*i+3]);
             if (q.norm() < 1e-8) throw std::invalid_argument("Quaternion of particle " + lexical_cast<std::string>(i) + " has zero length.");
             s.get_particle(i).q = q.normalised();
           }
         },
         nb::for_getter(nb::rv_policy::move),
         "Orientations of all particles as an (N, 4) array of unit quaternions (w, x, y, z).");
  // -------------------------------------------------------------- NeighbourList
  nb::class_<NeighbourList>(m, "NeighbourList", "Global neighbour list shared by pair potentials and aligners.")
    .def(nb::new_([](SystemPtr sys, nb::handle params, nb::kwargs kw)
         {
           pairs_type p = to_params(params, kw);
           double rcut = DEFAULT_CUTOFF, pad = DEFAULT_PADDING;
           if (p.find("rcut") != p.end()) rcut = lexical_cast<double>(p["rcut"]);
           if (p.find("pad") != p.end()) pad = lexical_cast<double>(p["pad"]);
           auto nl = std::make_shared<NeighbourList>(sys, sys->get_messenger(), rcut, pad, p);
           sys->get_messenger()->msg(Messenger::INFO, "Created neighbour list with cutoff " + lexical_cast<std::string>(rcut) +
                                                     " and padding distance " + lexical_cast<std::string>(pad) + ".");
           return nl;
         }),
         "system"_a, "params"_a = nb::none(), "kwargs"_a,
         "NeighbourList(system, rcut=3.0, pad=0.5, **options). Options such as build_faces=True or "
         "triangulation=True are passed as keywords.")
    .def("build", &NeighbourList::build)
    .def("rescale_cutoff", &NeighbourList::rescale_cutoff, "scale"_a)
    .def_prop_ro("cutoff", &NeighbourList::get_cutoff);
}
