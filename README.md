# Rayleigh–Bénard code with point particles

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

`job.sbatch` is an example Slurm script; adjust the account, modules and core count. The z planes are split among the MPI ranks, so use fewer ranks than `N3M`.

## Running

Run `./boutnp` (or `mpirun -np N ./boutnp`) in a directory containing `bou.in`, `ppart.in`, and the empty folders `movie/` and `outputdir/`.

### `bou.in`

Each value line is preceded by a header line, which is skipped.

| entry | meaning |
|---|---|
| `N1M N2M N3M` | number of cells in x, y, z |
| `NSST` | time scheme: > 1 is RK3 (use 3), otherwise AB2 |
| `NWRIT` | unused |
| `NREAD` | 0 = start from the initial condition in `CreateInitialConditions.F90`; 1 = restart from `continua_*.h5` |
| `NTST` | maximum number of time steps |
| `TPRINT` | unused |
| `TPIN` | interval (in time units) for diagnostics: Nusselt numbers, CFL, divergence check, statistics |
| `TMAX` | final time. On a restart it is counted from the restart time. |
| `WALLTIMEMAX` | wall-clock limit in hours. Restart files and statistics are written before stopping. |
| `ALX3` | domain height |
| `ISTR3`, `STR3` | z grid: 0 = uniform; 4 = tanh clustering at both plates (strength `STR3`); 6 = clipped Chebyshev clustering (`STR3` = number of clipped points; larger means milder clustering) |
| `REXT1 REXT2` | domain lengths in x and y |
| `RA PRA` | Rayleigh and Prandtl numbers |
| `DT` | initial (or fixed) time step |
| `RESID` | stop if the maximum local divergence exceeds this value |
| `CFLMAX` | target CFL when the time step is variable |
| `TSTA` | time after which statistics are accumulated |
| `STAREAD` | 1 = continue accumulating statistics from `stafield_data.h5` |
| `inslws inslwn` | velocity condition at the bottom/top plate: 1 = no-slip, 0 = free-slip |
| `IDTV` | 1 = variable time step (CFL = `CFLMAX`, capped at `DTMAX`); 0 = fixed `DT`, stop if CFL > `CFLLIM` |
| `TFRAME` | interval for 3D snapshots in `movie/` |

### `ppart.in`

Set `NPOINTPART = 0` to run without particles.

| entry | meaning |
|---|---|
| `NPOINTPART` | number of particles |
| `IRESETPART` | 1 = seed particles randomly (fixed seed) inside the box below, at rest relative to the fluid and at the local fluid temperature; 0 = read `outputdir/parthist.h5` |
| `TOUTPPART` | interval for particle snapshots |
| `1/FROUDE` | gravity on the particle (along −z), in free-fall units |
| `STOKES_NR` | Stokes number (momentum response time) |
| `RHO/RHO_F` | particle-to-fluid density ratio (sets β) |
| `TH_STOKES` | thermal response time |
| `TWOWAY` | 1 = particles feed momentum and heat back to the fluid |
| `PART_DIAM` | particle diameter / `ALX3`; used for the particle volume in two-way coupling and the particle Reynolds number |
| `CP_P/CP_F` | particle-to-fluid heat capacity ratio (two-way heat coupling) |
| `LX_IN… LZ_IN`, `LX_OUT… LZ_OUT` | seeding box, as fractions of the domain size (start and end in each direction) |

## Output

| file | contents |
|---|---|
| `nu_vol.out` | time, Nu from the volume-averaged ⟨w·T⟩, mean temperature |
| `nu_plate.out` | time, Nu at the bottom plate, Nu at the top plate |
| `nu_diss.out` | time, Nu from kinetic dissipation, Nu from thermal dissipation (after `TSTA`) |
| `rms_vel.out` | time, volume rms of vx, vy, vz and of the total velocity (after `TSTA`) |
| `stafield_master.h5`, `stafield_data.h5` | x-averaged statistics on the (y, z) plane, the grid and the averaging time (accumulated after `TSTA`) |
| `movie/{pr,vx_,vy_,vz_,dn_}NNNNN.h5` | 3D snapshots of pressure, velocity and temperature every `TFRAME` |
| `continua_{temp,vx,vy,vz}.h5`, `continua_grid.dat` | restart files, written at the end of a run or at the wall-time limit. A restart on a different grid is interpolated. |
| `outputdir/parthist.h5` | particle restart file: positions (x, y, z, T), velocities and the AB2 history |
| `outputdir/parthist_NNNNN.h5` | particle snapshots every `TOUTPPART` |
| `axicor.out`, `fact3.out` | grid coordinates and metric factors |

### Post-processing

- `wnus.sh` prints the time-averaged Nusselt numbers (over the full record and over its second half).
- `analysis.jl` (Julia, with DelimitedFiles and HDF5) compares the means of the last two windows as a convergence check, and writes them to `nu_avg.out`.

## Notes

- `AUDIT_REPORT.md` lists the bugs found and fixed in the 2026 audit, and how the fixes were checked.
- The run stops with a message if the CFL is too large (fixed time step), dt becomes too small, the velocities diverge, or the divergence exceeds `RESID`.
