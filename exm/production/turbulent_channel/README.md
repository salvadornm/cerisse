# Production turbulent channel

This is the Mach 1.5 DNS setup from [turbulent_channel_compare](../../turbulent_channel_compare/README.md)
with WENO-Z5, no SGS model, 500 K no-slip walls and periodic x and z.
The original 4πH × 2H × 4πH/3 domain (H = 6.845 mm) has 1536 × 256 × 512
uniform cells (201,326,592 total). The spacings are 56.00, 53.48 and
56.00 µm. A maximum box size of 64 gives 768 boxes before any additional
splitting for load balance.


## Cost

Real time of 10000 steps of medium mesh(768 x 128 x 256)  is approx. 54 mins (185 steps/min) with 1 GPU A100 using CUDA12


## Run on a cluster

From this directory with AMReX available in lib/amrex and an MPI compiler
loaded, build and launch inside a compute allocation. Adjust the Slurm
task count to match your allocation.

```sh
make -j 8
srun -n 96 ./channel-weno5-none-supersonic3d.gnu.MPI.ex inputs
```

For a quick check in a separate run directory, append these overrides
to the launch command and use four ranks.

```sh
max_step=3 "amr.n_cell=192 32 64" amr.max_grid_size=32 amr.plot_int=3 amr.checkpoint_files_output=0
```

The timestep follows dns_refined_xyz (Δt* = 5e-5). Check CFL and stability
before committing to 21 million steps (t* = 1050). Statistics accumulate
from startup, including the transient. The 15 fields contain first and
second moments of velocity, pressure, temperature and density plus the
three velocity cross moments. Plotfiles and checkpoints are scheduled
every million steps. Allow about 31.5 GiB per 21-field plotfile plus
checkpoint space. Use scratch storage and adapt the intervals to your quota.

## Render on one compute node

Use one Python process per image. Install dependencies in a virtual environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python plotsnapshot_xy.py plt1000000 -o xy.png
python plotq3d.py plt1000000 --height 0.5 -o vortices.png
```

The first script reads the middle z plane by default. Pass a zero-based
`--k` to change it. Both scripts use instantaneous momentum divided by
density and the supersonic forcing scale u* from prob.h.

The second script computes Q = (‖Ω‖² − ‖S‖²)/2 with centered differences,
periodic x/z and a reflected no-slip wall. It reads the bottom 0.5H and
one extra y layer by default. The gray base marks the wall. Color shows
u/u* on the isosurface. The default threshold is the 95th percentile of
positive Q, printed in units of (u*/H)². Pass the same positive `--q`
to compare snapshots. Reduce `--height` to lower memory use.

Matplotlib uses Agg. PyVista uses off-screen VTK and needs a working
headless OpenGL backend on Linux, such as EGL or Mesa OSMesa. For a
VTK build requiring X, run `xvfb-run -a python plotq3d.py plt1000000`.
