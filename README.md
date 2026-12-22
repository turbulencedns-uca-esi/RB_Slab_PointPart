# Rayleigh–Bénard code with point particles

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529424.svg)](https://doi.org/10.5281/zenodo.25529424)

A Fortran 90 + MPI direct numerical simulation (DNS) code for Rayleigh–Bénard convection in a horizontally periodic slab. It is derived from AFiD. Lagrangian point particles can be added, with one-way or two-way coupling of momentum and heat.

## What it solves

- **Domain:** periodic in x and y (lengths `REXT1`, `REXT2`), bounded by two plates in z (height `ALX3`). Gravity points along −z.
- **Equations:** incompressible Navier–Stokes in the Boussinesq approximation, plus temperature.
  - Free-fall units: the velocity scale is √(gαΔT·H), the time scale H/U.
  - The viscous term is scaled by 1/√(Ra/Pr) and the thermal diffusion by 1/√(Ra·Pr).
- **Temperature:** T = 1 at the bottom plate and T = 0 at the top (`SetTempBCs.F90`). Each plate can be set to fixed temperature or fixed flux per (x,y) point with `lwtb`/`uwtb` (1 = fixed temperature, the default).
- **Discretisation:**
  - Second-order finite differences on a staggered grid.
  - Low-storage RK3 (or AB2) time stepping, with the viscous terms treated implicitly by factored ADI.
  - Pressure correction: FFT in x and y, tridiagonal solve in z.
- **Parallelisation:** MPI slabs in z (`kstart..kend`). The x/y transposes use `mpi_routines.F`.
- **Point particles** (`CalcPointPVel.F90`, `UpdatePointParticlePosition.F90`):
  - Equation of motion:

    dv/dt = β·Du/Dt + (u − v)/St − (1/Fr)·ẑ,  with β = 3/(1 + 2ρ_p/ρ_f)

  - Particle temperature relaxes to the fluid temperature with time constant `TH_STOKES`.
  - Fluid quantities are interpolated trilinearly to the particle position.
  - Positions are advanced with AB2; the first step uses Euler unless a history was restored.
  - Particles are periodic in x and y and reflect elastically at the plates.
  - With `TWOWAY=1`, the reaction force (excluding the particle's own reduced weight) and the heat exchanged are deposited back onto the fluid grid.

## Building

You need an MPI Fortran compiler with HDF5 (`h5pfc`), FFTW3, and BLAS/LAPACK (MKL in the default Makefile).

```bash
mkdir -p movie outputdir      # output folders the code writes into
make                          # builds ./boutnp
```

The Makefile is set up for Intel (`FC = h5pfc -r8 -O3 -qno-openmp`, linked against MKL). For gfortran with OpenBLAS/reference LAPACK, use something like:

```make
FC = h5pfc -fdefault-real-8 -fdefault-double-8 -O2 -cpp
LINKSAFTER = -lfftw3 -llapack -lblas -lhdf5_fortran -lhdf5 -lz -ldl -lm
```

`job.sbatch` is an example Slurm script; adjust the account, modules and core count. The z planes are split among the MPI ranks, so use fewer ranks than `nzm`.

## Running

Run `./boutnp` (or `mpirun -np N ./boutnp`) in a directory containing `input.nml` and the empty folders `movie/` and `outputdir/`.

### `input.nml`

The run parameters are a Fortran namelist, split into the groups below. Inside a group, entries are `name = value` in any order, and `!` starts a comment. Anything left out keeps its default. A misspelt name stops the run with a message naming the group. The repository's `input.nml` is a commented example.

At startup, rank 0 writes every value it used to `input_used.nml`. Renaming that file to `input.nml` repeats the run exactly.

| group | entry | default | meaning |
|---|---|---|---|
| `&grid` | `nxm`, `nym`, `nzm` | required | number of cells in x, y (periodic) and z (wall-normal) |
| | `xlen`, `ylen` | required | domain lengths in x and y |
| | `zlen` | 1 | plate distance |
| | `istr_z`, `str_z` | 0, 0 | z grid: 0 = uniform; 4 = tanh clustering at both plates (strength `str_z`); 6 = clipped Chebyshev clustering (`str_z` = number of clipped points; larger means milder clustering) |
| `&timestep` | `dt` | required | first (or fixed) time step |
| | `idtv` | 1 | 1 = variable time step (CFL = `cflmax`, capped at `dtmax`); 0 = fixed `dt`, stop if CFL > `cfllim` |
| | `cflmax` | 1.0 | target CFL with a variable time step |
| | `dtmax` | `dt` | largest time step |
| | `cfllim` | 1.0 | CFL limit with a fixed time step |
| | `tmax` | 10³⁰ | final time. On a restart it is counted from the restart time. |
| | `ntst` | very large | maximum number of time steps |
| | `walltimemax` | 10¹⁰ | wall-clock limit in hours. Restart files and statistics are written before stopping. |
| | `tout` | 1.0 | interval (in time units) for diagnostics: Nusselt numbers, CFL, divergence check, statistics |
| | `resid` | 0.01 | stop if the maximum local divergence exceeds this value |
| | `nsst` | 3 | time scheme: 3 = RK3, 1 = Adams–Bashforth |
| `&physics` | `rayleigh` | required | Rayleigh number |
| | `prandtl` | 1.0 | Prandtl number |
| `&walls` | `noslip_lower`, `noslip_upper` | 1, 1 | velocity condition at the bottom/top plate: 1 = no-slip, 0 = free-slip |
| `&run` | `nread` | 0 | 0 = start from the initial condition in `CreateInitialConditions.F90`; 1 = restart from `continua_*.h5` |
| `&output` | `tframe` | 10³⁰ | interval for 3D snapshots in `movie/` |
| | `tsta` | 0 | time after which statistics are accumulated |
| | `staread` | 0 | 1 = continue accumulating statistics from `stafield_data.h5` |

A minimal `input.nml`:

```fortran
&grid      nxm = 64, nym = 64, nzm = 64, xlen = 1.0, ylen = 1.0 /
&timestep  dt = 1.0e-4, dtmax = 0.01, tmax = 50.0 /
&physics   rayleigh = 1.0e6 /
```

**Old `bou.in` files.** If there is no `input.nml`, the code reads `bou.in` in the old fixed layout. The `input_used.nml` it writes is then the converted namelist.

### Point particles: `&particles`

The particle parameters are a further group of `input.nml`. Leave the group out, or set `npart = 0`, to run without particles.

| entry | default | meaning |
|---|---|---|
| `npart` | 0 | number of particles |
| `ireset_part` | 1 | 1 = seed particles randomly (fixed seed) inside the seeding box, moving with the fluid and at the local fluid temperature; 0 = read `outputdir/parthist.h5` |
| `tout_part` | 10³⁰ | interval for particle snapshots |
| `inv_froude` | 0 | 1/Fr: gravity on the particles (along −z), in free-fall units |
| `stokes_number` | required | Stokes number (momentum response time) |
| `density_ratio` | 1 | particle-to-fluid density ratio ρ_p/ρ_f (sets β) |
| `thermal_stokes` | required | thermal response time |
| `twoway` | 0 | 1 = particles feed momentum and heat back to the fluid |
| `diameter` | required | particle diameter / `zlen`; used for the particle volume in two-way coupling and the particle Reynolds number |
| `cp_ratio` | 1 | particle-to-fluid heat capacity ratio (two-way heat coupling) |
| `seed_lo`, `seed_hi` | 0,0,0 and 1,1,1 | seeding box: start and end in x, y, z, as fractions of the domain size |

`stokes_number`, `thermal_stokes` and `diameter` are only required when `npart > 0`. The `&particles` values used are also written to `input_used.nml`.

**Old `ppart.in` files.** If `input.nml` has no `&particles` group, the code reads `ppart.in` in the old fixed layout. If that file is missing too, the run has no particles.

## Output

| file | contents |
|---|---|
| `nu_vol.out` | time, Nu from the volume-averaged ⟨w·T⟩, mean temperature |
| `nu_plate.out` | time, Nu at the bottom plate, Nu at the top plate |
| `nu_diss.out` | time, Nu from kinetic dissipation, Nu from thermal dissipation (after `tsta`) |
| `rms_vel.out` | time, volume rms of vx, vy, vz and of the total velocity (after `tsta`) |
| `stafield_master.h5`, `stafield_data.h5` | x-averaged statistics on the (y, z) plane, the grid and the averaging time (accumulated after `tsta`) |
| `movie/{pr,vx_,vy_,vz_,dn_}NNNNN.h5` | 3D snapshots of pressure, velocity and temperature every `tframe` |
| `continua_{temp,vx,vy,vz}.h5`, `continua_grid.dat` | restart files, written at the end of a run or at the wall-time limit. A restart on a different grid is interpolated. |
| `outputdir/parthist.h5` | particle restart file: positions (x, y, z, T), velocities and the AB2 history |
| `outputdir/parthist_NNNNN.h5` | particle snapshots every `TOUTPPART` |
| `axicor.out`, `fact3.out` | grid coordinates and metric factors |

### Post-processing

- `wnus.sh` prints the time-averaged Nusselt numbers (over the full record and over its second half).
- `analysis.jl` (Julia, with DelimitedFiles and HDF5) compares the means of the last two windows as a convergence check, and writes them to `nu_avg.out`.

## Notes

- The run stops with a message if the CFL is too large (fixed time step), dt becomes too small, the velocities diverge, or the divergence exceeds `resid`.

## License and citation

This code is released under the MIT License (see `LICENSE`). It derives from AFiD, which is in the public domain.

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own DOI; the concept DOI [10.5281/zenodo.25529424](https://doi.org/10.5281/zenodo.25529424) always resolves to the latest version, and `CITATION.cff` (the "Cite this repository" button on GitHub) gives the citation. Please also cite the method papers:
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007
- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- M. R. Maxey and J. J. Riley, "Equation of motion for a small rigid sphere in a nonuniform flow", *Phys. Fluids* 26, 883–889 (1983), doi:10.1063/1.864230 (point-particle model)
