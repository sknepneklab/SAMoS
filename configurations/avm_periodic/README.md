# Active Vertex Model in a periodic box

Example of the Active Vertex Model (AVM) of

> D. L. Barton, S. Henkes, C. J. Weijer and R. Sknepnek, *Active Vertex Model for cell-resolution
> description of epithelial tissue mechanics*, PLoS Comput. Biol. **13**, e1005569 (2017).

Cell centres are particles. Cells are their Voronoi polygons, i.e., the dual of the Delaunay
triangulation, which is kept Delaunay by edge flips (T1 transitions) at every time step. The energy is

    E = sum_i [ K/2 (A_i - A0)^2 + Gamma/2 P_i^2 ] + sum_junctions Lambda l,

and the junction tension sets the preferred shape index, Lambda = -p0 Gamma sqrt(A0). Each cell
is self-propelled with speed v0 along a director that diffuses with rate Dr. The box is periodic,
so there is no tissue boundary.

## Files

* `avm_periodic.py` runs a single simulation:

      python avm_periodic.py --p0 3.9 --v0 0.1 --Dr 0.1 --n 256 --steps 20000

  The output in `avm_output/` is `cells.pvd` (cell polygons with area, perimeter, shape index,
  stress, ...) and `particles.pvd` (cell centres with the triangulation). Open both in ParaView.

  Options `--zeta-cell`, `--zeta-vertex` and `--eta-shape` add wet (cell-cell) friction with the
  `rel_velocity_wet` integrator, and `--gamma-dry` sets the friction with the substrate (1 by
  default; with 0 the net self-propulsion force on the tissue is removed):

      python avm_periodic.py --p0 3.9 --zeta-cell 5 --zeta-vertex 1

* `scan_p0.py` scans p0 across the solid-fluid transition and writes `scan_p0.dat` and `scan_p0.png`:

      python scan_p0.py --steps 40000

## Expected results

Units: A0 = pi, K = 1, Gamma = 1, mobility 1. Parameters: v0 = 0.1, Dr = 0.1, N = 256 cells,
dt = 0.01, 2000 relaxation steps followed by 40000 steps. Output of `scan_p0.py --steps 40000`:

| p0    | <q>    | D = MSD/4t |
|-------|--------|------------|
| 3.50  | 3.8014 | 1.1e-4     |
| 3.60  | 3.8037 | 1.4e-4     |
| 3.70  | 3.8050 | 2.7e-4     |
| 3.75  | 3.8191 | 3.4e-4     |
| 3.80  | 3.8463 | 7.4e-4     |
| 3.85  | 3.8835 | 1.8e-3     |
| 3.90  | 3.9286 | 4.0e-3     |
| 4.00  | 4.0153 | 6.2e-3     |
| 4.10  | 4.1071 | 6.5e-3     |
| 4.20  | 4.2008 | 6.8e-3     |

Below p0* ~ 3.81, cells cannot reach their preferred shape. The observed shape index stays at
about 3.80 and cells hardly move (solid). Above p0*, cells adopt the preferred shape, <q> ~ p0,
and the tissue flows (fluid). Even in the fluid, D stays well below the value for a free active
particle, v0^2/(2 Dr) = 0.05, because cells in a confluent tissue hinder each other.
