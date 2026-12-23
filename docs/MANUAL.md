# RB_Slab_PointPart — User manual

1. [Overview](#1-overview)
2. [Equations, units and parameters](#2-equations-units-and-parameters)
3. [Numerical method and grid](#3-numerical-method-and-grid)
4. [Building](#4-building)
5. [Running](#5-running)
6. [Input file `input.nml`](#6-input-file-inputnml)
7. [Restarts](#7-restarts)
8. [Output](#8-output)
9. [Stops and troubleshooting](#9-stops-and-troubleshooting)
10. [Known limitations](#10-known-limitations)

---

## 1. Overview

The code computes Rayleigh–Bénard convection between two horizontal plates by direct numerical
simulation. The domain is periodic in x and y. Lagrangian point particles can be added, which
either follow the flow (one-way coupling) or also act back on it (two-way coupling of momentum
and heat).

A run reads `input.nml`, builds an initial condition or reads a restart, and advances in time.
It writes log files, 3D snapshots and particle snapshots on the way, and restart files and
statistics when it ends.

## 2. Equations, units and parameters

### 2.1 Fluid

Lengths are in units of the plate distance H (`zlen` = 1), velocities in units of the free-fall
velocity U = √(gαΔT·H), times in H/U and temperatures in ΔT:

```
∂u/∂t + (u·∇)u = −∇p + √(Pr/Ra) ∇²u + T ẑ ,   ∇·u = 0
∂T/∂t + (u·∇)T = 1/√(Ra·Pr) ∇²T
```

Gravity points along −z. The control parameters are Ra (`rayleigh`), Pr (`prandtl`) and the
aspect ratios `xlen` and `ylen`.

**Boundary conditions.** T = 1 at the bottom plate and T = 0 at the top one. Each plate is
no-slip or free-slip (`noslip_lower`, `noslip_upper`). `SetTempBCs.F90` sets the temperature
condition at every (x, y) point: `lwtb` (bottom) and `uwtb` (top) are 1 for a fixed temperature,
the default, and 0 for an adiabatic wall. Edit that file for patterned plates.

### 2.2 Point particles

Each particle has a position, a velocity v and a temperature T_p:

```
dx/dt   = v
dv/dt   = β Du/Dt + (u − v)/St − (1/Fr) ẑ ,   β = 3/(1 + 2 ρ_p/ρ_f)
dT_p/dt = (T − T_p)/St_T
```

- u, Du/Dt and T are the fluid values at the particle position.
- St is `stokes_number`, St_T is `thermal_stokes`, 1/Fr is `inv_froude` and ρ_p/ρ_f is
  `density_ratio`. St and St_T are response times in free-fall units. They are independent
  inputs: the code does not compute them from `diameter`.
- Lift is not included.
- Particles are periodic in x and y and reflect elastically at the plates.
- Particles do not collide with each other.

With `twoway` = 1, each particle also changes the momentum and temperature of the fluid cells
around it. The reaction is weighted with the ratio of particle volume (from `diameter`) to cell
volume, with `density_ratio` and, for heat, with `cp_ratio`. The particle's own reduced weight
is left out of the reaction.

## 3. Numerical method and grid

- **Space:** second-order central finite differences on a staggered grid.
- **Time:** low-storage third-order Runge–Kutta (`nsst` = 3) or Adams–Bashforth (`nsst` = 1).
  Viscous and diffusive terms are implicit, with factored (ADI) solves.
- **Pressure:** a correction at every substep makes the velocity divergence-free. The Poisson
  equation uses FFTs in x and y and a tridiagonal solve in z.
- **Particles:** advanced once per time step. The velocity uses explicit Euler; position and
  temperature use second-order Adams–Bashforth (Euler on the first step). Fluid values are
  interpolated trilinearly.
- **Parallelisation:** MPI slabs in z. Every process stores all the particles, and each
  particle is computed by the process that holds its slab. OpenMP threads are optional.

Positions of the variables in a cell (faces `xc`, `yc`, `zc`; centres `xm`, `ym`, `zm`):

| variable | x | y | z |
|---|---|---|---|
| `vx` | face | centre | centre |
| `vy` | centre | face | centre |
| `vz` | centre | centre | face |
| `temp`, `pr` | centre | centre | centre |

x and y are uniform. The z grid is set by `istr_z` and `str_z`:

| `istr_z` | grid |
|---|---|
| 0 | uniform |
| 4 | tanh clustering at both plates; larger `str_z` clusters more |
| 6 | Chebyshev points with int(`str_z`) points dropped at each end; larger `str_z` clusters less |

Choose `nxm` and `nym` with small prime factors (2, 3, 5) for the FFTs.

## 4. Building

You need:

- a Fortran compiler and an MPI library;
- **parallel** HDF5 with Fortran support (it provides the wrapper `h5pfc`);
- FFTW3 (double precision);
- LAPACK and BLAS. Use an optimised one (OpenBLAS or MKL).

```bash
make          # builds ./boutnp;  make -j4 also works
make clean    # removes the objects, modules and the program
```

The top of the `Makefile` sets the compiler (`FC`), the options (`FFLAGS`) and the libraries
(`LIBS`). It is set for gfortran, with lines to uncomment for the Intel compiler, MKL and a
debugging build. The current version was tested with gfortran only.

- **Real precision.** Every real is declared double precision in the source, so flags such as
  `-r8` or `-fdefault-real-8` are not needed. The kind `dp` is defined in `precision_mod`
  (`param.F90`). In new code, declare `real(dp)` and `complex(dp)`, write constants as
  `0.5d0` and convert integers with `real(i,dp)`.
- **gfortran 10 or later** needs `-fallow-argument-mismatch` for the MPI calls. Older
  versions do not know that flag.
- **`-march=native`** makes a program for the processor that compiles it. Remove it if the
  compute nodes have a different one.
- **OpenMP** is off by default. The Makefile says how to switch it on.

## 5. Running

1. Make a run directory with `boutnp` and `input.nml`. For a restart, add the files of §7.
2. Make the output folders. The code does not create them:

   ```bash
   mkdir -p movie outputdir
   ```

   `movie/` is for the 3D snapshots and `outputdir/` for the particle files.
3. Run:

   ```bash
   mpirun -np 8 ./boutnp > log.out
   ```

The z planes, and in the pressure solver the horizontal modes, are divided among the processes.
Keep their number at or below the smallest of `nxm`/2+1, `nym` and `nzm`.

On a cluster, set `walltimemax` (hours) below the limit of the queue, with time to spare for
writing the restart files. A job killed by the scheduler writes none.

## 6. Input file `input.nml`

The run parameters are a Fortran namelist, split into groups. Inside a group, entries are
`name = value` in any order, and `!` starts a comment. Anything left out keeps its default. A
misspelt name, or a missing required entry, stops the run with a message. The repository's
`input.nml` is a commented example.

At startup, rank 0 writes every value it used to `input_used.nml`. Renaming that file to
`input.nml` repeats the run.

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

A step is an output step when `mod(time, tout) < dt`; the second step of a run is one too.

### 6.1 Particles: `&particles`

Leave the group out, or set `npart = 0`, to run without particles.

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

`stokes_number`, `thermal_stokes` and `diameter` are only required when `npart` > 0.

### 6.2 Old input files

If there is no `input.nml`, the code reads `bou.in` in the old fixed layout. If `input.nml` has no
`&particles` group, it reads `ppart.in` in the old fixed layout, if that file exists. The
`input_used.nml` it writes is then the converted namelist.

## 7. Restarts

At the end of a run the code writes, replacing older files of the same name:

| file | contents |
|---|---|
| `continua_vx.h5`, `continua_vy.h5`, `continua_vz.h5`, `continua_temp.h5` | datasets `Vx`, `Vy`, `Vz`, `temp` |
| `continua_grid.dat` | grid size, time and z stretching |
| `outputdir/parthist.h5` | particles: `xp` (x, y, z, T), `vxp`, `vyp`, `vzp` and the history for Adams–Bashforth |

To continue, set `nread` = 1, and `ireset_part` = 0 to continue the particles too. `tmax` is
counted from the restart time. To continue the statistics, set `staread` = 1 and keep
`stafield_*.h5`.

**Another grid.** If the grid size or z stretching differ, the fields are interpolated linearly.
Each direction can have at most twice the old number of points. The domain size must be the same;
this is not checked. Allow a transient before averaging.

The pressure is not stored. It starts from zero and recovers in the first steps, so a restarted
run is not bit-identical to an uninterrupted one.

## 8. Output

### 8.1 Time series

One line per output step:

| file | columns |
|---|---|
| `nu_vol.out` | time, 1 + √(Ra·Pr) ⟨v_z T⟩, ⟨T⟩ (volume averages) |
| `nu_plate.out` | time, −∂T/∂z at the bottom plate, the same at the top plate (second-order, averaged over the plate) |
| `nu_diss.out` | time, Nusselt number from the kinetic dissipation, the same from the thermal dissipation (after `tsta`) |
| `rms_vel.out` | time, volume rms of vx, vy, vz and of the total velocity, times √(Ra/Pr) (after `tsta`) |

In a statistically steady, well-resolved run without two-way coupling, the time averages of all
the Nusselt numbers agree. Their differences measure the resolution.

- `wnus.sh` prints the averages over the full record and over its second half.
- `analysis.jl` (Julia, with DelimitedFiles and HDF5) compares the means of the last two windows
  as a convergence check, and writes them to `nu_avg.out`.

### 8.2 Statistics

`stafield_data.h5` has averages in x, on the (y, z) plane, **summed** over the output steps after
`tsta`. The number of samples is `averaging_time` in `stafield_master.h5`, which also has
`X_cordin`, `Y_cordin`, `Z_cordin`, `Ra` and `Pr`.

| dataset | quantity |
|---|---|
| `Vx_mean`, `Vy_mean`, `Vz_mean`, `temp_mean` | means |
| `Vx_rms`, `Vy_rms`, `Vz_rms`, `temp_rms` | squares of the total value: rms = √(X_rms/N − (X_mean/N)²) |
| `tempvz_mean` | v_z T |
| `kindiss_mean`, `thediss_mean` | kinetic and thermal dissipation |

```python
import h5py, numpy as np
N  = h5py.File('stafield_master.h5')['averaging_time'][0]
d  = h5py.File('stafield_data.h5')
T  = d['temp_mean'][()] / N                # shape (nzm, nym)
T2 = d['temp_rms'][()] / N
profile = T.mean(axis=1)                   # average in y
rms     = np.sqrt(T2.mean(axis=1) - profile**2)
```

### 8.3 Snapshots

| file | contents |
|---|---|
| `movie/vx_NNNNNNN.h5`, `vy_`, `vz_`, `dn_` | 3D fields every `tframe`: datasets `Vx`, `Vy`, `Vz`, `temp` |
| `outputdir/parthist_NNNNNNN.h5` | particles every `tout_part`, laid out as in the restart file |

NNNNNNN = nint(100·time), so frames less than 0.01 apart overwrite each other. In h5py the fields
have shape (`nzm`, `nym`+1, `nxm`+1); the last point in x and y is the periodic image of the
first. Pressure is not written.

### 8.4 Other files

`axicor.out` and `fact3.out` have the z grid and its metric factors. `Total_time.out` has the wall
time of the run.

## 9. Stops and troubleshooting

| message | meaning | restart and statistics written? |
|---|---|---|
| `Total Iteration Time` | `tmax` or `ntst` reached | yes |
| `Restart file updated at exit` | `walltimemax` reached | yes |
| `cfl too large` | fixed dt: CFL above `cfllim` | no |
| `dt too small` | variable dt below 10⁻⁸ | no |
| `velocities diverged` | a velocity above 1000, or NaN | no |
| `too large local residue for mass conservation` | divergence above `resid`; the place is printed | no |

Read the end of the log to know how a run ended. The exit status does not say it.

- **Crash at the first snapshot:** `movie/` or `outputdir/` is missing.
- **Velocities diverge or dt collapses:** lower `cflmax` or `dtmax`. With two-way particles, check
  that the particle volume is small compared with that of a cell.
- **Small Stokes numbers:** the particle drag is explicit, so dt must be smaller than about
  `stokes_number` and `thermal_stokes`. Set `dtmax` accordingly.

## 10. Known limitations

- No periodic checkpoints: restart files are only written at the end.
- The initial condition (`CreateInitialConditions.F90`) is T = 0 and a small two-dimensional
  velocity in the (y, z) plane that does not depend on x. Without particles or another
  perturbation, a run started from it stays two-dimensional until round-off grows.
- Every process stores all the particles, which limits their number.
