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
* VTK 9 (optional; needed for VTP output)
* CGAL 5 (optional; needed for tissue/cell simulations)

Boost is no longer used by SAMoS itself. Note that CGAL still uses some Boost headers internally.

## 3. Building and installing

The package is built with scikit-build-core:

    pip install .

If VTK is not found automatically, point CMake to it, e.g.

    CMAKE_ARGS="-DVTK_DIR=$HOME/Library/VTK/9.2/lib/cmake/vtk-9.2" pip install .

CMake options: `SAMOS_USE_VTK`, `SAMOS_USE_CGAL` (both ON by default), `SAMOS_NATIVE_ARCH`
(build with `-march=native`), `ENABLE_DOXYGEN`.

For development, an in-tree build that copies the compiled module into `python/samos`:

    cmake -S . -B build-dev -DSAMOS_COPY_TO_SOURCE=ON -DVTK_DIR=...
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

## 6. SOURCE DIRECTORY STRUCTURE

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

## 7. CREDITS

### Lead developer:

Rastko Sknepnek (University of Dundee, UK) 

### Major contributors to the code:

Silke Henkes (University of Aberdeen, UK)   - many tools for building inital configurations and analysis tools <br />
Daniel Barton (University of Dundee, UK)    - tools for building and analysing tissue mechanics simulations <br />
Amit Das (National Institute for Biological Sciences, India)  - tools for building and analysing actomyosin simulations 




