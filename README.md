# Soft Active Matter on Surfaces (SAMoS)

SAMoS is a particle-based simulation code for active matter confined to curved surfaces.
The C++ core is exposed to Python as the `samos` package (built with
[nanobind](https://github.com/wjakob/nanobind)). Every SAMoS class is available directly
in Python, so a simulation is a short Python script.

## 1. Quick example

```python
import samos

msg = samos.Messenger("messages.msg")
box = samos.Box(30, 30, 30)
sys = samos.System("sphere.dat", box, msg)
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

## 2. Requirements

* C++17 compiler
* Python 3.9 or newer, NumPy
* CMake 3.18 or newer
* GNU Scientific Library (GSL)
* zlib
* CGAL 6 (optional, header-only; needed for tissue/cell simulations)

Boost is no longer used by SAMoS itself. Note that CGAL still uses some Boost headers internally.
VTP output for ParaView is written by SAMoS directly and does not need the VTK library.

## 3. Building and installing

The package is built with scikit-build-core:

    pip install .

If CGAL is not found automatically, point CMake to it, e.g.

    CMAKE_ARGS="-DCGAL_DIR=$HOME/Library/CGAL/CGAL-6.2.1/lib/cmake/CGAL" pip install .

CMake options: `SAMOS_USE_CGAL` (ON by default), `SAMOS_NATIVE_ARCH`
(build with `-march=native`), `ENABLE_DOXYGEN`.

For development, an in-tree build that copies the compiled module into `python/samos`:

    cmake -S . -B build-dev -DSAMOS_COPY_TO_SOURCE=ON -DCGAL_DIR=...
    cmake --build build-dev -j 8
    PYTHONPATH=python python -m pytest tests

## 4. Running

Run a script with `python my_simulation.py`.

A command-line tool is also installed:

    samos info                      # version, optional features and available objects
    samos run old_config.conf       # run a legacy configuration file
    samos convert old_config.conf   # translate a legacy .conf file into a Python script

The legacy `.conf` reader is provided for converting old work; new simulations should be written in Python.

## 5. Tutorials

A detailed tutorial can be found in `doc/tutorial/tutorial.html`. The tutorial text still shows
the old `.conf` syntax. The matching Python scripts are in `doc/tutorial/examples`.

## 6. Tissues: the Active Vertex Model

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

## 7. SOURCE DIRECTORY STRUCTURE

```
samos 
   /FormerAnalysis   - some earlier versions of scripts for data analysis
   /analysis         - current set of tools for analysing simulation results 
   /python/samos     - Python package (pure-Python part; the compiled module _samos is built from src/python)
   /tests            - pytest test suite
   /configurations   - contains set of directories with examples of different systems that can be studies with SAMoS. Some directories 
                       contain Python scripts for generating initial configurations. 
   /doc              - Doxygen files for generating documentation
   /utils            - Several additional utilities for building initial configuration 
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

## 8. CREDITS

### Lead developer:

Rastko Sknepnek (University of Dundee, UK) 

### Major contributors to the code:

Silke Henkes (University of Aberdeen, UK)   - many tools for building inital configurations and analysis tools <br />
Daniel Barton (University of Dundee, UK)    - tools for building and analysing tissue mechanics simulations <br />
Amit Das (National Institute for Biological Sciences, India)  - tools for building and analysing actomyosin simulations 




