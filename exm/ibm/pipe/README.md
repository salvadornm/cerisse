# Turbulent pipe flow with an immersed wall

Two x-aligned cases share one executable and a closed cylinder. Use
[periodic](inputs_periodic) to compare statistics with a published DNS and
[developing](inputs_developing) to test the inlet, outlet and early wall-layer
growth. Both use a 320 × 48 × 48 Cartesian grid (737,280 cells, 40 across
the diameter). The cylinder is 0.1 m in diameter and the domain is 0.75 m
long. Cell spacings are 2.34375 × 2.5 × 2.5 mm.

## Reference and scope

The quantitative reference is DNS-A in [Pirozzoli et al., JFM 926, A28
(2021)](https://doi.org/10.1017/jfm.2021.727). The [authors' database](https://newton.dma.uniroma1.it/pipe/)
lists a 15R periodic domain, bulk Reynolds number 5300, friction Reynolds
number 180.3 and Darcy friction factor 0.03700. The original incompressible
DNS uses 256 × 67 × 256 points in azimuth, radius and axial distance.
Here the nominal bulk speed is 35 m/s (Mach ≈ 0.10), reference density is
1 kg/m³, ν = Uref D / 5300, and the wall is isothermal at 300 K.
The gas has constant transport coefficients and Pr = 0.71. The solver uses
fourth-order skew-symmetric convection without artificial dissipation, fourth-order
viscous fluxes, RK3 and no explicit SGS model. With Δx⁺ ≈ 8.45 and
Δy⁺ = Δz⁺ ≈ 9.02 this is a coarse test of IBM behaviour. Near-wall
gradients and turbulence intensities need a grid refinement study.

- **Periodic** uses the pressure-gradient equivalent 2ρ₀uτ²/R with
  uτ = 180.3ν/R and the corresponding energy source. The force is fixed,
  so the resulting bulk Reynolds number is a prediction. A normalized
  one-seventh-power profile with three-dimensional disturbances seeds the flow.
- **Developing** uses a nearly uniform inlet with a thin wall taper and
  deterministic time-dependent disturbances. Inlet pressure is extrapolated.
  The outlet fixes static pressure and extrapolates density and momentum.
  There is no body force. [This entry-length study](https://doi.org/10.1016/j.flowmeasinst.2025.103170)
  motivates checking the sensitivity to inlet disturbances near Re = 5000.
  This case examines the first 7.5D only. Its synthetic inlet is not a
  reproduction of the study's turbulence intensity or a fully developed inlet.

The IBM handles the stationary no-slip sidewall. Unlike the capped
[prototype](../pipe_IBM/README.md), the STL extends 0.1 m beyond each end
so that AMReX can apply axial boundary conditions. Keep both caps beyond
the ghost cells if you change the domain. The 128-sided cylinder uses
outward normals and `interior_is_solid = false`.

## Build and run

From `exm/ibm/pipe`, generate `pipe.stl` once for both cases with Python 3.
Run [geometry.py](geometry.py) again after changing the geometry. The build
requires AMReX in `lib/amrex` and leaves the STL untouched.

```sh
python geometry.py
make -j 8
mkdir -p plot
mpiexec -n 4 ./main3d.gnu.MPI.ex inputs_periodic
mpiexec -n 4 ./main3d.gnu.MPI.ex inputs_developing
```

For a startup check append `max_step=400 amr.plot_int=100 amr.plot_file=plot/smoke amr.checkpoint_files_output=0`
to one launch command. Use explicit paths to analyze it, for example
`python validate.py periodic plot/smoke00400`.

The two runs write `plot/plt*` and `plot/developing_plt*` respectively.
At 200,000 steps and 1 µs per step each spans about 9.3 nominal flow-through
times. Budget approximately 9 GiB for periodic plots (every 1,000 steps)
and 4.5 GiB for developing plots (every 2,000 steps), plus checkpoints.
Periodic checkpoints are off by default. To enable them for a longer run
append `amr.checkpoint_files_output=1 amr.check_file=plot/periodic_chk`.

## Short periodic mass test

[inputs_mass](inputs_mass) halves L to 0.375 m (3.75D) and uses 160 × 48 × 48
cells. This halves the total cell count while keeping the original cell size,
radius, forcing, transport, wall reconstruction, CFL 0.1 and RK3. The same STL
covers both boxes. The initial perturbations scale with the box length, so
compare the two schemes on the same short box. Use the long box for DNS.

From this directory, generate the geometry if needed and use fresh output
directories. Skew4 is the default. The alternative uses characteristic
LLF–WENO-Z5. Both use fourth-order viscous derivatives.

```sh
python geometry.py
make -j 8 SCHEME=skew
make -j 8 SCHEME=weno5
mkdir -p long_skew long_weno5
mpiexec -n 5 ./main3d.gnu.MPI.ex inputs_mass amr.plot_file=long_skew/plt
mpiexec -n 5 ./pipe-weno53d.gnu.MPI.ex inputs_mass amr.plot_file=long_weno5/plt
python mass_balance.py long_skew long_weno5 -o schemes
```

The nominal end time is 20 ms with a 40,000-step limit. For a startup
check append `max_step=500 amr.plot_int=100` to each run. Keep step zero.
To compare saved Skew4 runs at fixed timestep and fixed CFL, use

```sh
python mass_balance.py plot_fixdt plot --skew-flux -o timesteps
```

The CSV and figure use physical time. The script integrates density over
all `sld == 0` cell volumes, checks that the mask is stationary and
reports 100 (M(t)/M(0) − 1). Negative values indicate net loss. With
periodic ends, no wall penetration and no mass source, the target is zero.
This tests the discrete fluid inventory, using whole cells at the curved
wall. The common-time summary interpolates between adjacent snapshots
and never extrapolates beyond the shorter run.

Only use `--skew-flux` for nondissipative Skew runs. It reconstructs the
instantaneous mass flux at y and z fluid/ghost crossings from saved states,
using the two-point formula in `Skew.h::flux_dir_ibm`. Positive values
mean net outward flow. This is a snapshot diagnostic, not a time integral
of all RK stages. WENO uses a different numerical flux. Its mass drift is
measured directly from density without this option.

## Compare with DNS and check development

Use Python with NumPy, Matplotlib and yt. Download the reference once if
it is absent, then pass `--dns` to use the local file or `--dns PATH` for
a different location. No network connection is needed while plotting.

```sh
test -f Pipe_profiles_Retau180.dat || curl -fLO https://newton.dma.uniroma1.it/pipe/stat/Pipe_profiles_Retau180.dat
python validate.py periodic --dns -o plot/periodic
python validate.py developing -o plot/developing
```

The commands above use all available snapshots, including startup. For
quantitative comparisons use evenly spaced snapshots after the transient.
Bounds are inclusive step numbers. Use `--plot-dir DIR` for other runs.
Do not mix snapshots from different runs or output intervals.

```sh
python validate.py periodic --start 100000 --end 149000 --dns -o plot/window1
python validate.py periodic --start 150000 --end 200000 --dns -o plot/window2
```

These windows are examples. Check that the bulk velocity has stabilized,
that axial RMS persists, and that mean and RMS profiles agree between
windows. Extend the run if they drift. One nominal flow-through takes
about 21,429 steps. Use multiple flow-through times for averaging.
The DNS comparison has no automatic pass threshold.

## Averaging

No in-solver statistics are required. The script forms u = Xmom/Density
and its square on fluid cells. For the periodic case it averages over
time, x and symmetry-related cells at the same radius. It subtracts the
squared mean there before pooling variances in annuli and taking the
square root. This avoids counting the mean radial shear as fluctuations.

For denser sampling with fewer snapshots, a separate online statistics
setup would require `indicies_stat_t` in the closure and `cns.record_stats = 1`.
The supplied pipe build uses `indicies_t`. This script uses instantaneous
fields only. Cumulative means starting at step zero include the transient.

[validate.py](validate.py) reads the solver's `sld` mask, rejects gaps in
the fluid core and verifies axial invariance. Expect 1,264 fluid centers per
section and a +0.586% discrete area error on this grid. It writes a PNG
and three CSV files per prefix. With `--dns`, an additional `_dns.csv`
contains Cerisse and interpolated reference values in wall units.

- `_history.csv` tracks bulk velocity, Reynolds number and mean mass flux.
- `_axial.csv` tracks mass flow, static pressure and bulk velocity along x.
  Compare time-averaged inlet and outlet flow after transients have passed.
- `_profiles.csv` contains mean and RMS axial velocity in 20 annuli.
  Periodic averages include all x. Developing profiles use ±0.1D around
  x/D = 0.5, 2, 4, 6 and 7.

For the periodic case the script uses the DNS axial velocity and axial
variance (columns 2 and 4), interpolated at the sampled wall distances.
Errors are unweighted across overlapping bins. The reported Darcy factor
8(uτ/Ub)² assumes steady force balance at the reference density. It is
derived from the forcing and measured speed, not an independent wall-stress
measurement. Compare the mean and RMS profiles as well as Re_b. Repeat at
640 × 96 × 96 with a smaller timestep to assess resolution sensitivity.

## Streamwise velocity snapshot

From `exm/ibm/pipe` with NumPy, Matplotlib and yt installed, run

```sh
python plotsnapshot_xy.py plot/plt01300 -o xy.png
```

A bare name such as `plt01300` also resolves under `plot/`. On the
48-cell spanwise grid the script averages Xmom/Density on the two planes
bracketing z = 0. Gray marks cells where either plane is solid (`sld != 0`).
