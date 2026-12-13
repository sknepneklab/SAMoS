"""SAMoS -- Soft Active Matter on Surfaces.

The SAMoS C++ classes are exposed directly. A typical script::

    import samos

    msg = samos.Messenger("messages.msg")
    box = samos.Box(30.0, 30.0, 30.0)
    sys = samos.System("sphere.dat", box, msg)
    nlist = samos.NeighbourList(sys, rcut=2.4, pad=0.5)

    constraints = samos.Constrainer(sys)
    constraints.add("sphere", r=10)

    pot = samos.Potential(sys)
    pot.add_pair("soft", nlist, k=10.0, a=1.0)
    aligner = samos.Aligner(sys)
    aligner.add_pair("polar", nlist, J=1.0)

    integrators = samos.IntegratorManager(sys, constraints, pot, aligner, nlist)
    integrators.set_dt(0.01)
    integrators.add("nve", limit=0.0001)

    sim = samos.Simulation(sys, integrators, constraints, pot, aligner, nlist)
    sim.add_dump(samos.Dump(sys, "sphere", nlist, type="full", freq=1000, multi=True, coordinate=True))
    sim.add_log(samos.Logger(sys, "sphere.log", pot, aligner, freq=100, soft_energy=True))
    sim.run(10000)

Parameters are given as keyword arguments and/or a dict (needed for names
that are Python keywords, e.g. ``{"lambda": -5.7}``). ``True`` sets a flag
(``multi=True``), ``False``/``None`` omits the parameter, numbers are
converted to text, so ``freq=1e3`` and ``freq=1000`` are equivalent.

Legacy ``.conf`` command files can be converted with ``samos convert``
or run directly with ``samos run`` (see :mod:`samos.legacy`).
"""

from ._samos import (
    Aligner,
    Box,
    Constrainer,
    Dump,
    IntegratorManager,
    Logger,
    Messenger,
    NeighbourList,
    Particle,
    PopulationManager,
    Potential,
    Simulation,
    System,
    available,
    has_cgal,
    has_vtk,
)

__version__ = "0.2.0"

__all__ = [
    "Aligner",
    "Box",
    "Constrainer",
    "Dump",
    "IntegratorManager",
    "Logger",
    "Messenger",
    "NeighbourList",
    "Particle",
    "PopulationManager",
    "Potential",
    "Simulation",
    "System",
    "available",
    "has_cgal",
    "has_vtk",
]
