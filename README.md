# Rayleigh–Bénard code with point particles

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529424.svg)](https://doi.org/10.5281/zenodo.25529424)

A Fortran 90 + MPI direct numerical simulation (DNS) code for Rayleigh–Bénard convection in a horizontally
periodic slab, derived from AFiD. Lagrangian point particles can be added, with one-way or two-way coupling
of momentum and heat.

## What it solves

- **Domain:** periodic in x and y, bounded by two plates in z, with gravity along −z.
- **Equations:** incompressible Navier–Stokes in the Boussinesq approximation, plus temperature, in
  free-fall units.
- **Boundary conditions:** T = 1 at the bottom plate and T = 0 at the top one, each no-slip or
  free-slip. Adiabatic patches can be set in `SetTempBCs.F90`.
- **Point particles:** fluid acceleration (added mass), Stokes drag, gravity and heat exchange:

  dv/dt = β·Du/Dt + (u − v)/St − (1/Fr)·ẑ,  with β = 3/(1 + 2ρ_p/ρ_f)

  With two-way coupling the reaction force and heat go back to the fluid.
- **Discretisation:** second-order finite differences on a staggered grid; low-storage RK3 or
  Adams–Bashforth with implicit viscous terms; pressure correction with FFTs in x and y and a
  tridiagonal solve in z.
- **Parallelisation:** MPI slabs in z, optional OpenMP threads.

**Full documentation:** [docs/MANUAL.md](docs/MANUAL.md). It covers the equations and units, the grid,
every input parameter, restarts, the output files and their layout, and troubleshooting.

## Building

You need an MPI Fortran compiler with parallel HDF5 (the `h5pfc` wrapper), FFTW3, and LAPACK/BLAS.

```bash
make          # builds ./boutnp
```

The Makefile is set up for gfortran, with lines for the Intel compiler, MKL and a debugging build. All
reals are double precision in the source, so flags such as `-r8` are not needed.

## Running

```bash
mkdir -p movie outputdir       # the code does not create them
mpirun -np 4 ./boutnp         # in a directory with input.nml
```

The run parameters are in `input.nml`, a Fortran namelist. Anything left out keeps its default, and a
misspelt name stops the run with a message. The repository's `input.nml` is a commented example. A
minimal one:

```fortran
&grid      nxm = 64, nym = 64, nzm = 64, xlen = 1.0, ylen = 1.0 /
&timestep  dt = 1.0e-4, dtmax = 0.01, tmax = 50.0 /
&physics   rayleigh = 1.0e6 /
```

`walltimemax` is in hours. The code writes the values it used to `input_used.nml`; renaming that file
to `input.nml` repeats the run. Old `bou.in` and
`ppart.in` files still work when there is no `input.nml`. The manual, §6, lists every parameter.

Particles are a further group, `&particles`. Without it, or with `npart = 0`, there are none.

## Output

| file | contents |
|---|---|
| `nu_vol.out`, `nu_plate.out`, `nu_diss.out` | Nusselt numbers from ⟨w·T⟩, from the plates and from the dissipation rates |
| `rms_vel.out` | volume rms velocities |
| `stafield_data.h5`, `stafield_master.h5` | x-averaged statistics on the (y, z) plane |
| `movie/` | 3D snapshots of velocity and temperature |
| `outputdir/` | particle restart file and snapshots |
| `continua_*` | restart files, written at the end of a run |

`wnus.sh` prints the time-averaged Nusselt numbers. `analysis.jl` (Julia) compares the last two
averaging windows as a convergence check.

## Notes

- Restart files are only written when a run ends normally, so set `walltimemax` below the limit of the
  queue.
- The initial condition does not depend on x. Without particles or another perturbation, the flow
  stays two-dimensional until round-off grows.
- The particle drag is explicit: keep `dtmax` below about `stokes_number` and `thermal_stokes`.

## License and citation

This code is released under the MIT License (see [LICENSE](LICENSE)). It derives from AFiD, which is in
the public domain.

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own
DOI; the DOI [10.5281/zenodo.25529424](https://doi.org/10.5281/zenodo.25529424) always resolves to the latest version, and
[CITATION.cff](CITATION.cff) (the "Cite this repository" button on GitHub) gives the citation. Please
also cite the method papers:

- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007
- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- M. R. Maxey and J. J. Riley, "Equation of motion for a small rigid sphere in a nonuniform flow", *Phys. Fluids* 26, 883–889 (1983), doi:10.1063/1.864230 (point-particle model)
