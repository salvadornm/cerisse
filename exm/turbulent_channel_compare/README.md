# Turbulent channel scheme comparison

This example extends Cerisse's turbulent channel with a common initial condition, wall treatment, molecular transport and forcing for WENO-Z5, TENO5 and KEEP6. The grids and flow parameters follow the channel cases in Hamzehloo et al. (2021), Sections 3 and 4.

## Cases

| Input | Flow target | Cells | Mode | Friction-scaled timestep |
| --- | --- | --- | --- | --- |
| `dns` | Mach 1.5, Reτ ≈ 222 | 128 × 128 × 128 | DNS setup | 2e−4 |
| `dns_debug` | Mach 1.5 | 128 × 128 × 128 | DNS debug through t* = 100 | 2e−4 |
| `dns_refined_x` | Mach 1.5 | 256 × 128 × 128 | DNS setup | 2e−4 |
| `dns_refined_y` | Mach 1.5 | 128 × 256 × 128 | DNS setup | 5e−5 |
| `dns_refined_z` | Mach 1.5 | 128 × 128 × 256 | DNS setup | 2e−4 |
| `dns_refined_xyz` | Mach 1.5 | 256 × 256 × 256 | DNS setup | 5e−5 |
| `dns_subsonic` | Quasi-incompressible, Reτ ≈ 180 | 128 × 128 × 128 | DNS setup | 5e−5 |
| `les_32x128x32` | Mach 1.5 | 32 × 128 × 32 | Implicit LES or WALE | 2e−4 |
| `les_64x64x64` | Mach 1.5 | 64 × 64 × 64 | Implicit LES or WALE | 2e−4 |
| `smoke` | Mach 1.5 | 16 × 16 × 16 | Four startup steps | 2e−4 |

The domain is 4πH × 2H × 4πH/3, with H = 6.845 mm, streamwise/spanwise periodicity and no-slip walls at 500 K. The initial density is 1 kg/m³. The streamwise force per unit volume is ρ_bulk u*²/H, where u* is based on bulk density and the prescribed equilibrium wall stress. The paper's Reτ* and Mτ* are 190.71 and 0.0955 for the supersonic case and 180 and 0.01 for the subsonic case. Molecular viscosity scales with T^0.7 and Pr = 0.7. WALE uses Cw = 0.325, Δ = (ΔxΔyΔz)^(1/3), and turbulent Pr = 1.

The paper uses stretched, node-based OpenSBLI grids. AMReX requires even cell counts, so the paper's 129- and 257-point directions use 128 and 256 cells. These decks use uniform, cell-centred Cartesian grids and Cerisse's second-order viscous discretization and SSPRK(3,3). For example, the first cell centre is at y+ ≈ 1.73 on the supersonic baseline and ≈ 0.87 with wall-normal refinement, using the target Reτ = 222. The paper's baseline is ≈ 0.81. KEEP6 is an additional scheme and runs with its artificial dissipation disabled. Cerisse's native TENO5 uses a cutoff of 1e−4. Scheme convergence, statistical stationarity and DNS resolution require assessing the resulting flow.

The debug input runs 500,000 steps and writes plotfiles at startup and every 10 friction time units. It disables checkpoints.

The production inputs run through t* = 1050 with plotfiles every 2 friction time units, so the default comparison samples t* = 50 through 1050. Each simulation takes 5.25 million steps at Δt* = 2e−4 or 21 million at Δt* = 5e−5. Plan compute and storage accordingly.

## Build and run

Run from this directory. Place it under `exm/` in a full Cerisse checkout or pass `AMR_SOLVER=/path/to/cerisse` to each make command. The source checkout needs `src/rhs/Keep.h` and AMReX sources in `lib/amrex`. Build with GNU Make and a C++20 compiler. On this Mac the build used `CXX=g++-15`.

```sh
for scheme in weno5 teno5 keep6; do
    make -j 8 SCHEME="$scheme"
done
python3 run.py smoke
python3 run.py dns
# Shorter DNS run using the KEEP6 build
python3 run.py dns_debug --scheme keep6
```

By default, the launcher runs all three schemes sequentially. Select one or more with repeated `--scheme` flags. Each case/build combination gets a fresh directory with inputs, plotfiles, solver log and run metadata.

```sh
# Implicit LES with all three schemes
python3 run.py les_32x128x32

# Explicit WALE LES with KEEP6
make -j 8 SCHEME=keep6 SGS=wale
python3 run.py les_32x128x32 --scheme keep6 --sgs wale
python3 run.py les_64x64x64 --scheme keep6 --sgs wale

# Quasi-incompressible DNS with WENO-Z5
make -j 8 SCHEME=weno5 MACH=subsonic
python3 run.py dns_subsonic --scheme weno5
```

For MPI builds, pass `USE_MPI=TRUE` to make and use `--exe-suffix 3d.gnu.MPI.ex --launch 'mpirun -np 8'` with the launcher. Use `--override KEY=VALUE` for Cerisse parameter overrides and `--output` to keep different trials separate. For fixed-step runs, Cerisse computes the stop time from `max_step * time_step`.

## Compare with published DNS

Install NumPy and yt in your Python environment. Install Matplotlib if using `--plot`.

```sh
python3 compare.py runs/dns/* --min-span 1000 --plot --output runs/dns_comparison
python3 compare.py runs/les_32x128x32/* --plot --output runs/les_comparison
python3 compare.py runs/dns_subsonic/* --mach subsonic --output runs/subsonic_comparison
```

The script downloads the reference file by default. Supply `--reference /path/to/file` to use a local copy. The supersonic comparison reads the Coleman–Kim–Moser Mach 1.5 mean and Reynolds stress tables and converts them using the factor 16.1 from Section 3 of Hamzehloo et al. The subsonic comparison reads the Vreman–Kuerten Chan180_S4_B3 mean and second-moment columns. The file header gives the actual 576 × 577 × 385 resolution and a 2πH/3 spanwise domain, which is half the span of the Cerisse inputs.

The script computes unweighted Reynolds moments over each x–z plane, integrates the moments in time, and then forms the covariances. It folds the two channel halves with the wall-normal sign change applied to the shear stress. It writes profiles in u* units, profile RMSE on the simulation grid, and the relative errors for centreline velocity and peak Reynolds stresses. Supersonic scalar targets come from Tables 1 and 2. For the subsonic case, the centreline value comes from Table 1 and the peaks are computed from the DNS profile.

Use `--max-relative-error FRACTION` to make the scalar errors a pass/fail check after selecting a tolerance appropriate to the grid, scheme and sampling interval. Use `--min-span` to enforce averaging duration. For a smoke check, set `--start 0 --end 0.0008` and leave the tolerance unset. Startup statistics test the workflow.

## Sources

- [Hamzehloo et al., On the performance of WENO/TENO schemes to resolve turbulence in DNS/LES of high-speed compressible flows](https://doi.org/10.1002/fld.4879)
- [Coleman–Kim–Moser Mach 1.5 DNS distribution](https://tmbwg.github.io/turbmodels/Other_DNS_Data/supersonic-channel.html)
- [Vreman–Kuerten Chan180_S4_B3 database](https://www.vremanresearch.nl/Chan180_S4_B3.html)
