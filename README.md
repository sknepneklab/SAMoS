# Soft Active Matter on Surfaces (SAMoS)

SAMoS is a particle-based simulation code for active matter confined to curved surfaces.
The C++ core is exposed to Python as the `samos` package (built with
[nanobind](https://github.com/wjakob/nanobind)). Every SAMoS class is available directly
in Python, so a simulation is a short Python script.

## 1. Quick example

```python
import samos

msg = samos.Messenger("messages.msg")
sys = samos.System("sphere.json", messenger=msg)   # box and particles (see Initial configurations)
nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)

constraints = samos.Constrainer(sys)
constraints.add("sphere", r=10)

pot = samos.Potential(sys)
pot.add_pair("soft", nlist, k=10.0, a=1.0)
pot.add_external("self_propulsion", alpha=1.0)

aligner = samos.Aligner(sys)
aligner.add_pair("polar", nlist, J=1.0)

integrators = samos.IntegratorManager(sys, constraints, pot, aligner, nlist)
integrators.set_dt(0.01)
integrators.add("brownian_pos", seed=0, mu=1.0)
integrators.add("brownian_align", seed=0, nu=0.01)

sim = samos.Simulation(sys, integrators, constraints, pot, aligner, nlist)
sim.add_dump(samos.Dump(sys, "sphere", nlist, type="vtp", freq=1000, multi=True))
sim.add_log(samos.Logger(sys, "sphere.log", pot, aligner, freq=100, velocity=True, soft_energy=True))
sim.run(10000)

print(sys.positions.shape)   # particle data as NumPy arrays
```

Parameters are passed as keyword arguments, as in the old configuration files
(`True` sets a flag; `False`/`None` omits the parameter). Use a dict for names
that are Python keywords, e.g. `sys.add_group("g1", {"type": 1})`.
`samos.available()` lists all constraints, potentials, aligners, integrators and
population controls by name. Outputs are flushed and closed when the
objects are destroyed (end of script, or `del` them).

The examples in `configurations/` and `doc/tutorial/examples/` are Python scripts.

## 2. Initial configurations

The initial state of a simulation (the box, particles, bonds, angles and the boundary of
tissues) is a single JSON file:

```json
{
  "format": "samos",
  "schema_version": 1,
  "box": {"lengths": [61.0, 61.0, 2.0], "periodic": true},
  "particles": [
    {"id": 0, "r": [-5.47, -28.83, 0.0], "n": [-0.90, -0.43, 0.0], "molecule": 0},
    {"id": 1, "r": [-4.69, -28.20, 0.0], "n": [-0.65, 0.76, 0.0], "molecule": 0},
    {"id": 2, "r": [-5.53, -27.66, 0.0], "n": [0.99, 0.15, 0.0], "molecule": 0}
  ],
  "bonds": [
    {"id": 0, "particles": [0, 1]},
    {"id": 1, "particles": [1, 2]}
  ],
  "angles": [
    {"id": 0, "particles": [0, 1, 2]}
  ],
  "metadata": {"description": "a short filament"}
}
```

`sys = samos.System("filaments.json", messenger=msg)` reads it.

* **box**: `lengths` (Lx, Ly, Lz) of the box, which spans -L/2 to L/2 in each direction, and
  `periodic` (default false).
* **particles** (required): `id` (0, 1, ..., N-1, in any order) and position `r` are required.
  Optional fields with their defaults:
  * `type` (1), `radius` (1);
  * velocity `v` (0), director `n` ([1, 0, 0]), normal `normal` (0), angular velocity `omega` (0);
  * rod `length` (1), periodic `image` ([0, 0, 0]), `parent` (-1), `mass` (1), `age` (0);
  * `molecule`: either all particles have it or none does. Ids are 0, ..., M-1; by default each
    particle is a molecule.
  * native area `A0` (π radius²) and `default_A0` (A0), for tissues.
  * orientation `q` (unit quaternion [w, x, y, z] that rotates the body frame into the box frame;
    by default the shortest rotation that takes the x axis into `n`; if `q` is given without `n`,
    the director is the body x axis) and `shape` (semi-axes [a, b, c] along the body x, y and z
    axes, which makes the particle an ellipsoid; see section 8).
  * `boundary` and `in_tissue` (tissues): a particle with `boundary` is part of the tissue unless
    `in_tissue` is false. If any particle has one of them, the groups `tissue`, `environment`,
    `boundary` and `internal` are created.
* **bonds** and **angles**: `id` (0, 1, ...), `particles` ([i, j] or [i, j, k], with j the vertex of
  the angle), `type` (1) and `exclude` (true). Excluded pairs do not interact through pair
  potentials.
* **boundary_neighbours**: pairs `[i, j]` of neighbouring boundary particles of a tissue.
* **num_types**: `{"particles": n, "bonds": n, "angles": n}`, needed only if a simulation will use
  more types than the configuration has (e.g. population control that changes particle types).
  Defaults to the largest type present.
* **metadata**: any JSON object, stored with the configuration.

The reader is strict, so a mistake does not pass silently. Duplicate or unknown keys,
missing or repeated ids, particles outside the box, non-numbers and similar errors stop the run,
and the error message points to the offending entry (e.g. `particles[12].r: particle is outside the box`).

Configurations are built in Python with `samos.Configuration`:

```python
conf = samos.Configuration(box=(61.0, 61.0, 2.0), periodic=True)
ids = conf.add_particles(r, n=directors, molecule=chain_ids)    # arrays with one row per particle
conf.add_bonds(np.column_stack([ids[:-1], ids[1:]]))
conf.add_angles(np.column_stack([ids[:-2], ids[1:-1], ids[2:]]))
conf.write("filaments.json")
```

The generators in `configurations/MakeConfigurations` write JSON configurations when the output
file name ends in `.json`.

**Restarts.** `sys.write_configuration("state.json")` writes the current state of a simulation, and
`samos.Dump(sys, "state", type="json", freq=10000)` writes `state_<step>.json` files periodically.
Either can be used to start a new simulation.

**Legacy input.** Particle, bond, angle and boundary files in the old text format are still
read: `samos.System("plane.dat", samos.Box(100, 100, 10), msg, periodic=True)` followed by
`sys.read_bonds(...)`, `sys.read_angles(...)` and `sys.read_cell_boundary(...)`. They can be
converted into a single JSON file with

    samos convert-input filaments.input --box 61 61 2 --periodic \
        --bonds filaments.bonds --angles filaments.angles -o filaments.json

or with `samos.convert_legacy` from Python.

## 3. Requirements

* C++17 compiler
* Python 3.9 or newer, NumPy
* CMake 3.18 or newer
* nanobind 2 (taken from the Python environment; downloaded by CMake if it is not installed)
* GNU Scientific Library (GSL)
* zlib
* CGAL 6 (optional, header-only; needed for tissue/cell simulations)
* nlohmann/json (single header, bundled in `third_party/`)

Boost is no longer used by SAMoS itself. Note that CGAL still uses some Boost headers internally.
VTP output for ParaView is written by SAMoS directly and does not need the VTK library.

## 4. Building and installing

The package is built with scikit-build-core:

    pip install .

If CGAL is not found automatically, point CMake to it, e.g.

    CMAKE_ARGS="-DCGAL_DIR=$HOME/opt/CGAL-6.2.1/lib/cmake/CGAL" pip install .

nanobind: `pip install .` installs it in its build environment. A direct CMake build uses
`nanobind_DIR` if set, otherwise the nanobind package of the Python given by `Python_EXECUTABLE`
(`pip install nanobind` or `conda install -c conda-forge nanobind`); if neither has it, CMake
downloads a pinned release (nanobind 2.15.0 from PyPI, checked against its SHA-256). Set
`SAMOS_FETCH_NANOBIND=OFF` to forbid the download (e.g. for offline builds).

CMake options: `SAMOS_USE_CGAL` (ON by default), `SAMOS_FETCH_NANOBIND` (ON),
`SAMOS_NATIVE_ARCH` (build with `-march=native`), `ENABLE_DOXYGEN`.

For development, an in-tree build that copies the compiled module into `python/samos`:

    cmake -S . -B build-dev -DSAMOS_COPY_TO_SOURCE=ON -DCGAL_DIR=...
    cmake --build build-dev -j 8
    PYTHONPATH=python python -m pytest tests

## 5. Running

Run a script with `python my_simulation.py`.

A command-line tool is also installed:

    samos info                      # version, optional features and available objects
    samos run old_config.conf       # run a legacy configuration file
    samos convert old_config.conf   # translate a legacy .conf file into a Python script
    samos convert-input particles.dat --box 100 100 10 -o particles.json   # legacy input files -> JSON

The legacy `.conf` reader is provided for converting old work; new simulations should be written in Python.

## 6. Tutorials

A detailed tutorial can be found in `doc/tutorial/tutorial.html`. The tutorial text still shows
the old `.conf` syntax. The matching Python scripts are in `doc/tutorial/examples`.

## 7. Tissues: the Active Vertex Model

The `vertex_particle` ("vp") pair potential implements the Active Vertex Model (AVM) of
D. L. Barton, S. Henkes, C. J. Weijer and R. Sknepnek, PLoS Comput. Biol. 13, e1005569 (2017).
Particles are cell centres; cells are the dual polygons (Voronoi cells) of their Delaunay
triangulation, which is kept Delaunay at every step by edge flips (T1 transitions). The energy is

    E = sum_i [ K_i/2 (A_i - A0_i)^2 + Gamma_i/2 P_i^2 ] + sum_junctions lambda_ij l_ij

    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5, triangulation=True)
    pot.add_pair('vp', nlist, K=1.0, gamma=1.0, params={'lambda': -3.9*np.sqrt(np.pi)}, compute_stress=True)
    pot.set_pair_type_params('vp', type=2, K=2.0, gamma=0.5, params={'lambda': -4.0})      # per cell type
    pot.set_pair_params('vp', type_1=1, type_2=2, params={'lambda': -2.0})                 # heterotypic junctions

Tissues can have an open boundary (see `configurations/cells_fixed`) or be periodic. In a periodic
box (`System(..., periodic=True)`) all tissue particles must have `boundary 0`. The periodic
Delaunay triangulation is built with CGAL's periodic triangulation for square boxes and from
periodic images for rectangular boxes (`NeighbourList` option `periodic_triangulation='auto'`,
`'cgal'` or `'images'`). Cell polygons are built from circumcentres of the triangles (Voronoi
tessellation); `centroid=True` uses triangle centroids instead.

Options of the `vp` potential: `K`, `gamma`, `lambda` (also per type and per pair of types),
`compute_stress` (cell stress, `Particle.stress`), `include_boundary` (include the energy of
boundary cells of open tissues), `phase_in` and `mesh_update_steps`. The mesh is available
in Python as `System.mesh` (cell areas, perimeters, neighbours, cell polygons and triangles).

`configurations/avm_periodic` is a complete example: `avm_periodic.py` runs an active tissue and
`scan_p0.py` scans the preferred shape index p0 across the solid-fluid transition at p0* ~ 3.81.

### Wet friction (cell-cell dissipation)

The integrator `rel_velocity_wet` (adapted from AJM) adds friction between cells to the friction
with the substrate. At zero temperature, cell-centre velocities solve the force balance
`D v = F`, where `D` is the Hessian of the Rayleigh dissipation function
`R = 1/2 sum_rates w |rate|^2` with four kinds of rates:

| coefficient   | rate                                                     | weight                                 |
|---------------|----------------------------------------------------------|----------------------------------------|
| `gamma`       | `v_i` (dry friction with the substrate)                  | `gamma` of the cell                    |
| `zeta_cell`   | `v_i - v_j` for neighbouring cells (shared junction)     | mean of the two cells                  |
| `zeta_vertex` | `u_g - u_f`, the ends of each junction                   | mean of the two corners                |
| `eta_shape`   | `u_k - U_i`, polygon corners relative to their mean      | `eta_shape / n_i` (n_i corners)        |

Corners of the cell polygons (circumcentres or centroids of the triangles) move with the
cells, `u_f = sum_i (d r_f / d r_i) v_i`, so vertex and shape friction couple the cells sharing a
corner. A corner's `zeta_vertex` is the mean over the cells that share it. Wet rates vanish for a
uniform translation of the tissue.

    integrators.add('rel_velocity_wet', gamma=0.1, zeta_cell=5.0, zeta_vertex=1.0, eta_shape=0.5)
    wet = integrators.get('rel_velocity_wet')
    wet.set_type_params(type=2, zeta_cell=2.0)       # per cell type
    wet.diagnostics                                   # solver iterations, residual, dissipated power, ...
    wet.friction_forces('cell_contact')               # dry, cell_contact, vertex_edge, cell_shape, total
    particles, D = wet.friction_matrix()              # dense D, for small systems

Options: `group` (particles outside it do not move and anchor the tissue, e.g. the fixed boundary
of `configurations/cells_fixed`), `include_boundary` (boundary cells of open tissues are cells,
closed through their centre), `frame` (`auto`, `zero_mean`, `lab`), `force_balance` (`error`,
`frame_reaction`), `force_balance_atol`, `force_balance_rtol`, `solver_tolerance` (1e-10),
`solver_max_iter` (10000) and `max_move` (largest displacement per step; larger steps are rejected
with an error). Defaults: `gamma` 0, `zeta_cell` 1, `zeta_vertex` 0, `eta_shape` 0.

Without dry friction and anchors, a connected tissue can translate freely. Its velocity is then
fixed by zero mean velocity, and the net force on it must vanish (`force_balance='error'`) or is
removed (`'frame_reaction'`, e.g. for self-propelled cells). Contact friction alone damps every
relative motion of cell centres; vertex and shape friction alone do not, so a cell needs `gamma > 0`
or `zeta_cell > 0`. The integrator checks this before every step and stops with an error that
names the offending particle. The linear system is solved with a block-Jacobi preconditioned
conjugate gradient method, starting from the velocities of the previous step. The integrator has
no thermal noise (`temperature` must be 0). With `Dump(..., record_force_types=True)` VTP files
include the friction forces `Force_wet_dry`, `Force_wet_cell_contact`, ... .
`avm_periodic.py --zeta-cell 5 --zeta-vertex 1` runs the AVM example with wet friction.

### VTP output

`Dump(sys, name, nlist, type='vtp', freq=...)` writes ASCII VTK PolyData files (`name_<step>.vtp`)
and a ParaView collection `name.pvd` with the simulation time of each snapshot. SAMoS writes
these files itself; the VTK library is not needed. Open the `.pvd` file in ParaView.

* Default: particles as points with their data (Id, Type, Velocity, Force, Director, Stress, ...).
  `include_bonds=True` adds bonds and `include_mesh=True` adds the tissue mesh (edges and
  triangles); cell data `Kind` is 1 for bonds, 2 for mesh edges and 3 for triangles.
  In periodic systems, elements that cross the box boundary are drawn using periodic images of
  their particles (points with `Image` = 1).
* `dual=True`: cells as polygons with Id, Type, Area, Perimeter, ShapeIndex, NativeArea, Centre,
  Velocity, Force, Director and Stress. `dual_boundary=True` also includes boundary cells.

## 8. Ellipsoids and Brownian dynamics of rigid bodies

Particles carry an orientation (quaternion `q`, body frame to box frame); a particle with `shape`
is an ellipsoid with these semi-axes along its body axes. The integrators, potential and activity
below follow `fix brownian`, `fix brownian/sphere`, `fix brownian/asphere` and
`pair_style gayberne` of LAMMPS.

**Integrators** (overdamped, dr = F/γt dt + sqrt(2 T dt/γt) ξ, and rotations by
φ = τ/γr dt + sqrt(2 T_rot dt/γr) η):

* `brownian_pos`: positions only (LAMMPS `brownian`), with `gamma_t` (or its inverse `mu`).
* `brownian_sphere`: positions and rotations with `gamma_t` and `gamma_r`; the director rotates
  with the particle.
* `brownian_asphere`: friction along the body axes `gamma_t_eigen` and `gamma_r_eigen` (three
  values each, `inf` freezes motion along/about that axis; for particles in the xy plane use
  `gamma_t_eigen=[gx, gy, inf]`, `gamma_r_eigen=[inf, inf, gr]`). The director is the body vector
  `dipole` ([1, 0, 0]) in the box frame.

Common parameters: `seed`, `temperature`, `rotation_temp` (temperature of rotations; default
`temperature`), `rng` (`uniform`, the default of `brownian_sphere`/`brownian_asphere`, `gaussian`,
the default of `brownian_pos`, or `none`), `rotation_style` (`geometric`, exact rotation, or
`projection`, LAMMPS style first-order update) and `planar_rotation` (rotations about z only).
Constraints (e.g. `plane`, `sphere`) act on the director; the orientation follows it.

**Gay-Berne potential** (`pot.add_pair("gay_berne", nlist, ...)`): `epsilon`, `sigma`, `rcut`,
`gamma` (1), `upsilon` (1), `mu` (2) and relative well depths `epsilon_a`, `epsilon_b`, `epsilon_c`
for contacts along the body x, y and z axes (all types, or per type with
`pot.set_pair_type_params("gay_berne", type=1, epsilon_a=0.2)`); `set_pair_params` sets
`epsilon`, `sigma` and `rcut` for pairs of types. It gives forces and torques (`sys.torques`).
Two spheres interact with Lennard-Jones (shifted with `shifted=True`). Note that the semi-axes are
given in `shape`, while LAMMPS uses diameters.

**Activity** (`pot.add_external("self_propulsion", alpha=..., ...)`): the force α n is along the
director, or along a body axis with `axis="x"` (`"y"`, `"z"`). It is polar by default; with
`nematic=True, tau=..., seed=...` its direction is reversed at random with rate 1/τ (a rotation by
π about a perpendicular body axis, which keeps the shape of the particle and reverses the
director).

**VTP output**: when there are ellipsoids, the particle VTP files contain `Orientation`,
`Semiaxes` and `ShapeTensor` (R diag(a, b, c) Rᵀ; in ParaView, the Tensor Glyph filter with this
tensor, a sphere glyph of radius 1 and scaling by eigenvalues draws the ellipsoids). `Dump(..., type="vtp", ellipsoids=True,
resolution=16)` writes the surfaces of all particles (ellipsoids and spheres) as polygons, with the
data of each particle on its points.

Examples in `configurations/active_ellipsoids` (polar activity by default, nematic with
`--nematic --tau 20`; `--help` lists all options):

* `active_ellipsoids.py`: active Gay-Berne ellipsoids in a periodic plane.
* `active_ellipsoids_3d.py`: the same in a periodic cubic box. The ellipsoids start at random
  positions with random orientations without overlaps (exact test with the Perram-Wertheim contact
  function). The surfaces in the VTP files grow with `--resolution` squared; the centres with
  `ShapeTensor` (`particles_*.vtp`) are a lighter alternative for large systems.

## 9. SOURCE DIRECTORY STRUCTURE

```
samos 
   /FormerAnalysis   - some earlier versions of scripts for data analysis
   /analysis         - current set of tools for analysing simulation results 
   /python/samos     - Python package (pure-Python part; the compiled module _samos is built from src/python)
   /tests            - pytest test suite
   /configurations   - contains set of directories with examples of different systems that can be studies with SAMoS. Initial
                       configurations are JSON files; MakeConfigurations contains Python scripts for generating them.
   /doc              - Doxygen files for generating documentation
   /utils            - Several additional utilities for building initial configuration 
   /third_party      - bundled third-party code (nlohmann/json)
   /src              - Source code 
      \aligner       - Implementations of different alignment interactions that control particle orientation 
         \pair       - Pairwise aligners (alignments between pairs of particles)
         \external   - Single particle aligners (such as alignment to the extrenal field)
      /constraints   - Implementations of constraints to different curved surfaces 
      /dump          - Handles output of the simulation data (it supports several standard formats, plain text, VTP, mol2, dcd, etc.)
      /integrators   - Implements several integrators of the equations of motion
      /log           - Handles logging of the simulation state (e.g., current time step, total energy, etc.)
      /messenger     - Handles info, warning and error messages produced by the code, as well as generating metadata (JSON of XML format)
      /population    - Handles 'population' control (e.g., cell division and death, particle type change, particle removal and addition, etc.)
      /python        - nanobind bindings (one Python class per C++ class)
      /simulation    - Registry of named objects, integrator/population managers, main simulation loop
      /potential     - Implements various interactions (some of them may not be actual potential)
         /angle      - Angle potentials for filament simulations
         /bond       - Bond potentials for filament simulations 
         /external   - Potentials (and forces) acting on a single particle (such as external field)
         /pair       - Pair (or multibody) forces acting as the result of interparticle interactions (e.g., Lennard-Jones)
      /system        - Definition of the base classes that define the system (particles, simulation box, mesh, etc.)
      /utils         - Utility code (random numbers, standard-library replacements for former Boost dependencies)
```

## 10. CREDITS

### Lead developer:

Rastko Sknepnek (University of Dundee, UK) 

### Major contributors to the code:

Silke Henkes (University of Aberdeen, UK)   - many tools for building inital configurations and analysis tools <br />
Daniel Barton (University of Dundee, UK)    - tools for building and analysing tissue mechanics simulations <br />
Amit Das (National Institute for Biological Sciences, India)  - tools for building and analysing actomyosin simulations 




