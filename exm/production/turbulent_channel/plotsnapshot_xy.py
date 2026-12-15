"""Save instantaneous streamwise velocity on an x-y plane."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from channel_data import open_channel, velocities


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plotfile")
    parser.add_argument("--k", type=int, help="zero-based z index (default: middle)")
    parser.add_argument("-o", default="snapshot_xy.png")
    args = parser.parse_args()
    ds, (nx, ny, nz), (dx, dy, dz) = open_channel(args.plotfile)
    k = nz // 2 if args.k is None else args.k
    if not 0 <= k < nz:
        parser.error(f"--k must be between 0 and {nz - 1}")
    u = velocities(ds, (0, 0, k), (nx, ny, k + 1), "X")[0, :, :, 0]
    fig, ax = plt.subplots(figsize=(13, 3), layout="constrained")
    image = ax.imshow(u.T, origin="lower", extent=(0, nx*dx, 0, ny*dy),
                      interpolation="nearest", cmap="inferno", vmin=0, vmax=20)
    ax.set(xlabel="x/H", ylabel="y/H",
           title=f"Streamwise velocity at z/H = {(k + 0.5)*dz:.3f}")
    fig.colorbar(image, ax=ax, label=r"$u/u_*$", extend="both", pad=0.02)
    fig.savefig(args.o, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
