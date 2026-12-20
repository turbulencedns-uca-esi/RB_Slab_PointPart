# Bug audit — RB_Slab_PointPart (commit 1f0a64f, 2024-04-30)

Static review only (code not compiled or run). All "High" items below were re-checked against the source.
Severity: **H** = wrong results / crash / hang in normal use, **M** = wrong in some configurations or a quantitative bias, **L** = latent, diagnostic-only, or cosmetic.

---

## Fix status (branch `audit-fixes`, uncommitted)

Fixed: **C1, C2, B1, B2, A1, A2, A3, A4, A5, A6, A7**, plus A8 (cell search works on any grid), A13 (vorticity ghosts), A14 (`renp`), A16 (extra argument).

- A4: the two-way forcing is now applied in the first RK substep of the next step, after `ImplicitAndUpdate*` and before the projection. Applying it after the projection left the velocity non-solenoidal and tripped the `resid` divergence check.
- A7: particles reflect elastically at the walls. This is a modelling choice and is easy to change in `UpdatePointParticlePosition`.
- In the wall half-cells, interpolation uses no-slip velocity, the wall temperature (`lwtb*denbs + (1-lwtb)*T_cell`, and the same with `uwtb`/`denbn` at the top), Du/Dt = 0 and extrapolated vorticity. Deposits go entirely to the wall cell.

Verification (gfortran 13 + OpenMPI + HDF5 in WSL, `-O0 -fcheck=all`, 32³ grid, istr3=6, 2000 particles seeded right up to the walls, two-way on):
- The original code aborts on the first particle step: `Index '0' of dimension 1 of array 'zm' below lower bound of 1`.
- The fixed code runs cleanly on 1, 2 and 4 ranks.
- The 2- and 4-rank results are identical to round-off, so the decomposition no longer affects the forcing fold.
- One-way and two-way runs differ only slightly.
- With 1/Fr = 2000, the particles settle onto the bottom wall and all of them stay inside the domain.

### Second pass: medium-severity items (also uncommitted)

All the medium items are fixed: **A9, A10, A11, A12, B3, B4, C3, C4, C5, C6, C7**.
- **A9:** the first particle step uses Euler, unless an AB2 history was restored. `ONparticle` now starts at 0.
- **A10:** InitPointP builds the cell-centred fields first. It uses the same ownership rule as CalcPointPVel, all-reduces `qVal*`, and starts particles at the local fluid temperature.
- **A11:** `parthist.h5` now also stores `v[xyz]po`, `dtempp(o)`, `qVal*`, `kalb*` and `vort*`. Files from older versions still load; the first step then falls back to Euler, with a message.
- **A12:** the reaction on the fluid excludes the particle's own (reduced) weight, `buoy_for`.
- **B3:** the periodic copies `vx(n1)` and `vy(:,n2)` are refreshed after CorrectVelocity.
- **B4:** the wall-normal vorticity derivatives use the no-slip wall values in the wall cells and stretched-grid central differences elsewhere.
- **C3:** CalcDissipationNu is rewritten:
  - Nu_eps_u = 1 + Pr⟨|∇u|²⟩ and Nu_eps_T = ⟨|∇T|²⟩.
  - Each derivative is evaluated at its own staggered location with its own volume weight, and the wall-face gradients are included.
  - The profiles `disste`/`dissth` are now physical dissipation rates, ν|∇u|² and κ|∇T|². **This changes what the stats file means.**
- **C4:** in restart interpolation, plane 0 and plane n3o are filled by linear extrapolation in the same way at both walls (vz = 0 at the top wall), on every rank that reaches a wall. The ghost check no longer accepts unread planes, `gridnew` supports istr3=4 (and stops on unknown values), and z grids use `alx3`.
- **C5:** every `h5dget_space_f` dataspace and the shared `filespace` are now closed.
- **C6/C7:** `analysis.jl` and `wnus.sh` now read the current output files and dataset names. `analysis.jl` writes `nu_avg.out` instead of overwriting its input, computes rms as sqrt(⟨q²⟩−⟨q⟩²) over t, x and y, and plots vz against `zc`.
- **Found while testing:** with `Npointpart=0` both the original and the fixed code crashed in InitPointP (`dbd(1)`). All particle calls are now skipped when `withppart` is false.
- **Small extras:** the particle snapshot file names use `i7.7` (A19 for particles).

Verification (same toolchain, `-fcheck=all`):
- The 2- and 4-rank two-way runs are still identical to round-off.
- A restart at t=0.2, with the particle history, matches the uninterrupted run at t=0.3 to about 1e-8 relative.
- A restart onto a 48³ grid on 3 ranks (interpolation path) runs cleanly.
- The no-particle run works.
- In pure conduction (Ra=1000, t=150), both the original and the fixed code give exactly 1 for Nu_vol, both plate Nu and both dissipation Nu. That is a consistency check, not proof that C3 is right: in conduction u=0 and T is linear. **The C3 metrics are not yet validated against a convective reference case.**
- `analysis.jl` and `wnus.sh` were not run.

### Third pass: low-severity items (also uncommitted)

All the low items are fixed: **A15, A17, A18, A19, A20, B5, B6, B7, B8, B9, C8, C9**, plus the three inherited solver issues.
- **A15:** the `jst.eq.n2m` stop went away with the deposition rewrite.
- **A17:** seeding uses `random_seed`/`random_number` with a fixed seed. Initial positions differ from the old `ran(seed)` sequence.
- **A18:** CalcPointPVel uses `dbd*alx3`, like InitPointP.
- **A19:** movie file names have 7 digits (`movie/vx_0001234.h5`). Post-processing that expects 5 digits needs updating. Names still collide if `tframe < 0.01`.
- **A20:** `CalcTracerVel.F90` is deleted.
- **B5:** both vz walls are zeroed independently, so on one rank `vz(:,:,n3)=0` too.
- **B6:** every RK substep uses its own `al*dt`, including the first step.
- **B7:** fixed temperature at the bottom is intended (user confirmed). Only the comment in SetTempBCs was wrong, and it is corrected.
- **B8:** the FFTW flag is now honestly `FFTW_ESTIMATE`, the same behaviour as before, plus `FFTW_UNALIGNED`, because the plans are executed on other arrays. `dfftw_cleanup_threads` runs once at shutdown instead of after every pressure solve.
- **B9:** `npunifx` is initialised to 0, and ImplicitAndUpdateVY has the interior-point loop. Temperature has no such loop: there is no object temperature defined for interior points. The IBM is inactive anyway.
- **C8:** `alloc_stat` is initialised. **C9:** OpenMP max-reductions use real scalars, and `vzcen` is private.
- **Inherited, tridiagonal:** `tripvmy_line.F` computes the last row with `n1f` instead of the stale loop index. Results don't change for the current callers, which pass constant coefficients.
- **Inherited, temperature wall:** the explicit fixed-temperature stencil is unchanged, so steady states don't change. The zero-flux stencil (`lwtb/uwtb=0`) is corrected (it assumed del1=0). The implicit wall rows in SolveImpTemp_Z now use the same stencil as the explicit operator. Per-column tridiagonal arrays are thread-private.
- **Inherited, pressure solve:** the singular mean mode (i=1, jmh=1) pins φ(1)=0 instead of factorising a singular matrix.

Verification: the 1-, 2- and 4-rank two-way runs agree to the last printed digit. The restart still matches the uninterrupted run to about 1e-8. Conduction still gives exactly 1. The zero-flux temperature branch is not exercised by these tests, because both plates are fixed-temperature.

Remaining caveat: the particle update is explicit, so dt must stay below the Stokes and thermal times (≈0.003 in `ppart.in`). With dt=5e-3 the test blew up, and nothing in the code enforces this limit.

---

## A. Point-particle module

| # | Sev | Location | Problem | Fix |
|---|---|---|---|---|
| A1 | H | `MpiAuxRoutines.F90:256-266` | `MpiAddGhosts` second exchange sends interior plane `q(kend)` **down** and adds the **upper** neighbour's `kend` plane into the local `kstart-1` ghost. Upper-ghost deposits are never folded; the lower ghost (read by `PPForceVel` as `for_zc_part(ic,jc,km)`) is polluted with another rank's data. | Second exchange: send `q(kend+1)` to `my_up`, recv from `my_down`, add to `q(kstart)`. Then `update_both_ghosts` on the force arrays. |
| A2 | H | `CalcPointPVel.F90:328-333` **and** `PPForceVel.F90:95-98` | `MpiAddGhosts` called twice per step in two-way mode; ghosts aren't zeroed, so cross-slab deposits are added twice. | Call it once. |
| A3 | H | `PPForceVel.F90:108-114`, `CalcPointPVel.F90:231-234` | Forcing = −(V_b/V_c)·ρ̂·F where F is an **acceleration** (`RHS = v + dt*F`) and `qheatbub` is a **rate**, but both are added straight to `vx/vy/vz/temp` without `dt` → coupling ∝ 1/dt. | Multiply by `dt` (or put the force in the RHS before the projection). |
| A4 | H | `PPForceVel.F90:102-117` | Applied after the projection and after the last halo exchange: ghosts of vx/vy/vz/temp and periodic copies `vx(n1)`, `vy(:,n2)` are stale for the next step; field is not solenoidal. Loop starts at `kc=kstart` → on rank 0 it forces `vz(:,:,1)`, the **bottom wall** (no-penetration violated). | Add forcing in RHS, or at least refresh ghosts/periodic copies and start vz loop at `kstartp`. |
| A5 | H | `UpdatePointParticlePosition.F90:48-53` | Periodic wrap uses period `tm(n1m)-tm(1) = L−Δx` (same in y). Particles jump one cell per crossing and never visit the strip `[0,Δx/2)∪(L−Δx/2,L]`. | `xp = modulo(xp, rext)` (and `rext2` for y); then handle `ist=0`/`ist+1=n1` via periodic indices in `interpol`/deposition. |
| A6 | H | `PointPartAuxRoutines.F90:52-53,95`, `CalcPointPVel.F90:74,210,220` | Wall cells in z: a particle below `zm(1)` gives `kst=0` → reads `zm(0)` (**out of bounds**, `zm` is 1:n3). Above `zm(n3m)` (allowed by `kendp=n3m+1` on last rank) uses `zm(n3)`, which is never set (=0) → negative spacing, and `vxc(:,:,n3)` is never computed. Interpolation weights and two-way `Volcell` are garbage in both near-wall half-cells — exactly where the thermal BL is. | Special-case the wall half-cells (interpolate to wall values at `zc(1)`/`zc(n3)`). |
| A7 | H | `UpdatePointParticlePosition.F90:55-57`, `indpos` | No wall treatment in z at all (commented out). A particle crossing z=0 or z=alx3 gives `acos(>1)=NaN` (istr3=6) → undefined index / crash. Inevitable for settling particles (`usfroude≠0`). | Reflect or deposit particles at walls. |
| A8 | M | `PointPartAuxRoutines.F90:40` | For `istr3≠6`, `k1=floor(pos*dx3)+1` assumes a **uniform** grid; wrong cell (and extrapolating weights) on the `istr3=4` tanh grid. | Binary search in `zc`. |
| A9 | M | `TimeMarcher.F90:27-31` | `ONparticle=1` is set **before** the first `UpdatePointParticlePosition`, so the Euler start branch is never used: first step is AB2 with `vxpo=0` → 1.5× overshoot. | Set `ONparticle=1` after the first update. |
| A10 | M | `InitPointP.F90:157-163` | `InitPointP` runs before `CentreVariables` has ever been called (vxc freshly zero-allocated) → initial particle velocities are 0, not the fluid velocity. Its ownership test (`kst≥kstart-1 .and. k1≤kend-1`) also differs from `CalcPointPVel` and leaves the lower half of each slab's top cell unowned. `qVal*` is not all-reduced, so `qValo` is 0 on the rank that owns the particle at step 1. `xp(:,4)` (particle T) is never initialised (=0). | Call `CentreVariables` first; use the same `kst` test; all-reduce qVal; initialise `xp(:,4)` from fluid T. |
| A11 | M | `PointPartIO.F90:15-34, 73-81` | Restart saves only `xp, vxp, vyp, vzp`. `vxpo, qValo*, kalbo*, dtemppo` restart as 0 → first post-restart step uses drag `(0 − v)/St` and AB2 with zero history (large kick for St≈0.003). | Save/restore the "old" arrays too. |
| A12 | M | `CalcPointPVel.F90:154-157, 231-233` | Two-way reaction uses −F_total, which includes the particle's own weight (`-usfroude`) and the undisturbed-flow term γ·Du/Dt. In steady settling F≈0, so the fluid feels nothing instead of the particle weight. (Physics check; harmless while `usfroude=0`.) | Couple only the hydrodynamic force (drag ± added mass). |
| A13 | L | `TimeMarcher.F90:90-92` | `update_upper_ghost(n1m,n2m,vorx)` on arrays of shape `(n1,n2,…)` → explicit-shape dummy is mis-strided, wrong planes exchanged and interior partly overwritten. Also the **lower** ghost is the one `interpol` needs and it is never filled. Only affects vorticity (lift currently disabled). | `update_both_ghosts(n1,n2,vorx,kstart,kend)` etc. |
| A14 | L | `CalcPointPVel.F90:41,325` | `renp(:)=1` on every rank, then all-summed → reported Re_p = true value + (numtasks−1). | Initialise to 0. |
| A15 | L | `CalcPointPVel.F90:212-215` | `stop` if `jst.eq.n2m` — currently unreachable only because of the wrong wrap (A5); becomes a crash once A5 is fixed. No check for ist. | Remove after fixing periodic indexing. |
| A16 | L | `CalcPointPVel.F90:326` | `MpiAllSumReal1D(dtempp,Npointpart,3)` extra argument (compiles only because there's no interface). | Drop `,3`. |
| A17 | L | `InitPointP.F90:123-127` | Nonstandard `ran(seed)` plus `seed=seed+seed*inp` overflows; not portable, and could collapse to 0. | `random_number` with `random_seed`. |
| A18 | L | `CalcPointPVel.F90:220-221` vs `InitPointP.F90:102` | `dbub=dbd` vs `dbd*alx3` — inconsistent if alx3≠1. | Pick one. |
| A19 | L | `PointPartIO.F90:62-65`, `Dump3DFiles.F90:51-53` | `i5.5` of `nint(time*100)` overflows to `*****` for t≥1000; collisions if output interval < 0.01. | Wider format / counter. |
| A20 | L | `CalcTracerVel.F90` | Dead second `CalcPointPVel` (undefined `q1p…`); not in Makefile, but would break the build if added. | Delete. |

## B. Navier–Stokes / thermal solver

| # | Sev | Location | Problem | Fix |
|---|---|---|---|---|
| B1 | H | `CalcMaxCFL.F90:39` | `cflm = max(cflm,qcf)` instead of `my_cflm`. `cflm` is gcurv's persistent variable → running max over the whole run: with `idtv=1`, dt can only shrink; with `idtv=0` it mixes `cflm*dt` into the max. | `my_cflm=max(my_cflm,qcf)`; `cflm=my_cflm` before the allreduce. |
| B2 | H | `CalcMaterialDerivative.F90:14,63,122,183` | `udx3=dx3*0.25` (uniform metric) for z-derivatives on the stretched grid (istr3=6, str3=25) → Du/Dt (added-mass/pressure force) wrong near walls. | Use `udx3m(kc)`/`udx3c(kc)` as in `ExplicitTerms*`. |
| B3 | M | `ImplicitAndUpdateVX.F90:108`, `ImplicitAndUpdateVY` | Periodic copies `vx(n1)=vx(1)`, `vy(:,n2)=vy(:,1)` done **before** `CorrectVelocity`, never refreshed; code using `i+1`/`j+1` (ExplicitTermsTemp h31/h32, ExplicitTermsVZ h32, CalcMaxCFL, CentreVariables) reads uncorrected velocities → small heat non-conservation / divergence at the periodic seam. | Redo periodic copies after `CorrectVelocity`. |
| B4 | M | `CalcVorticity.F90:21-40` | Wall cells use ghost `vx/vy(:,:,0)` that are never set to the no-slip mirror (frozen IC values); z-difference spacing ≈ only on stretched grid. | Use wall values. |
| B5 | L | `SolveImpVZ_Z.F90:94-98` | `if(kstart==1)…elseif(kend==n3m)` → with 1 rank top-wall `vz(:,:,n3)` never zeroed. | Two separate `if`s. |
| B6 | L | `TimeMarcher.F90:41-45` | For `ntime≤1`, `aldto=alm(1)*dt` used for all three RK substeps. | Use `al*dt`. |
| B7 | L | `SetTempBCs.F90` | Comment says bottom "fully adiabatic" but `lwtb=1` (Dirichlet). Confirm intent. | — |
| B8 | L | `InitPressureSolver.F90:141` | `FFTW_EXHAUSTIVE=64` is actually `FFTW_ESTIMATE` in FFTW3. `dfftw_cleanup_threads` every call under OpenMP would invalidate plans. | Use fftw3.f constants. |
| B9 | L | IBM (`ImplicitAndUpdateVY/Temp`) | Missing `npunifx` loop vs VX/VZ; `npunifx` never assigned. Inactive (`npunfx=0`). | — |

## C. MPI, diagnostics, I/O, post-processing

| # | Sev | Location | Problem | Fix |
|---|---|---|---|---|
| C1 | H | `GlobalQuantities.F90:50-52`, `CheckDivergence.F90:43` with `gcurv.F90:149,164` | `MpiMaxRealScalar` is an `MPI_REDUCE` to rank 0 (others get undefined `buf`), but every rank branches on `vmax`/`dmax` to exit the loop → ranks diverge → **hang** instead of clean abort. | Use `MpiAllMaxRealScalar`. |
| C2 | H | `CalcPlateNu.F90:70-81` | `MPI_IRECV(anussupp,…,status,ierr)` — `status` array passed as the request handle, never waited on; rank 0 writes `anussupp` before it arrives → upper-plate Nu in `nu_plate.out` unreliable; leaks a request every call. | Blocking `MPI_RECV` (or `MPI_REDUCE`). |
| C3 | M | `CalcDissipationNu.F90:63,67,71,83,107` | Swapped z-metrics (`udx3c` ↔ `udx3m`) in h13/h23/h33; wall-face gradients never included (biggest contribution); missing `Pr` factor in Nu_ε (fine only at Pr=1); inconsistent profile scaling. → dissipation Nusselt numbers biased. | See subagent notes; fix metrics, add wall terms, multiply by `pra`. |
| C4 | M | `ReadInitCond.F90`, `InterpolateGrid.F90:110,161-175,279-306` | Restart interpolation: top extrapolation branch is dead (plane n3o set to 0 instead of mirror; asymmetric with bottom); ghost bounds check off-by-one allows unread planes; `gridnew` doesn't support istr3=4. | — |
| C5 | M | `mpi_routines.F`, `Dump3DFiles.F90`, `StatRoutines.F90` | `h5dget_space_f` dataspaces (and some filespaces) never closed → memory grows with every dump. | `h5sclose_f`. |
| C6 | M | `analysis.jl` | Reads nonexistent `nusse.out` and then **overwrites** it; reads datasets `Vr_mean/Vth_*` that don't exist (code writes `Vy_mean`, `temp_*`); rms not computed as sqrt(⟨q²⟩−⟨q⟩²); 2D stats plotted as columns; uses `zc` instead of `zm`. | Update to current outputs. |
| C7 | M | `wnus.sh` | Reads `nusse.out`/`nusse3.out` (code writes `nu_vol.out`, `nu_diss.out`); "half" average uses the transient first half. | — |
| C8 | L | `AuxiliaryRoutines.F90` (all `Allocate*`) | `alloc_stat` tested even when allocation was skipped (uninitialised). | `alloc_stat=0`. |
| C9 | L | `GlobalQuantities.F90:31` | OMP `REDUCTION(max: vmax1,…)` names undeclared vars (latent; built with `-qno-openmp`). | — |

---

### Suggested fix order
1. **C1, C2, B1** — cheap, affect every run (hangs, dt never recovering, wrong plate Nu).
2. **A6, A7, A5** — particle crashes/out-of-bounds and periodicity.
3. **A1–A4** — two-way coupling is not usable as-is (wrong MPI fold, double count, missing dt, wall forcing).
4. **B2, A9–A11** — accuracy of the particle equation and start/restart transients.
5. Diagnostics/post-processing (C3–C7) before trusting dissipation Nu or the Julia plots.

Compiling once with `-O0 -check all -g -traceback` (already commented in the Makefile) and a short multi-rank run with particles near the walls should immediately reproduce A6 (out-of-bounds `zm(0)`) and A13.

## Performance

A gprof profile of a 64³ grid with 20 000 two-way particles on 1 rank showed that `tripvmy_line` took 46% of the run. It was called once for every x- and y-line of every implicit solve, and it refactorised identical constant coefficients each time.
- `TriPeriodicConst.F90` (new) factorises the periodic constant-coefficient system once per call.
- `SolveImpVXYZ_Y` sweeps all x-lines of a plane together, so its inner loop is contiguous and vectorises.
- `SolveImpVXYZ_X` sweeps lines in blocks of 16 to hide the serial recurrence.
- The arithmetic is the same, and the Nu outputs are bit-identical to the previous version.
- The x+y implicit solves went from 3.56 s to 0.48 s. Total profiled compute time fell from about 7.5 s to 4.4 s, roughly 40% less per step.
- `tripvmy_line.F` is no longer called, but it is kept.

The profile is now flat: particle interpolation and deposition, the MPI transposes (`PackZ_UnpackR` etc.) and the explicit terms each take under about 9%. More speed would need structural changes, such as particle binning by slab or overlapping communication, rather than local fixes.
