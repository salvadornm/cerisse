"""Save instantaneous pipe velocity at z=0, excluding IBM solid cells."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yt
from yt.frontends.boxlib.api import BoxlibDataset


def snapshot(path):
    ds = BoxlibDataset(str(path))
    if ds.index.max_level != 0:
        raise ValueError("Expected a single-level pipe plotfile")
    lo = ds.domain_left_edge.to_value()
    hi = ds.domain_right_edge.to_value()
    nx, ny, nz = ds.domain_dimensions
    dz = (hi[2] - lo[2]) / nz
    # Cell-centered data: interpolate velocity between the planes bracketing zero.
    k = -lo[2] / dz - 0.5
    if not 0 <= k <= nz - 1:
        raise ValueError("z=0 is outside the cell centers")
    if abs(k - round(k)) < 1e-10:
        k = round(k)
    first, last = int(np.floor(k)), int(np.ceil(k))
    edge = lo.copy()
    edge[2] += first * dz
    slab = ds.covering_grid(0, edge, [nx, ny, last - first + 1])
    fields = {name: (kind, name) for kind, name in ds.field_list}
    solid = slab[fields["sld"]].to_value() != 0
    rho = slab[fields["Density"]].to_value()
    mom = slab[fields["Xmom"]].to_value()
    if np.any((rho <= 0) & ~solid) or not np.isfinite(rho[~solid]).all():
        raise ValueError("Invalid fluid density")
    u = np.divide(mom, rho, out=np.zeros_like(mom), where=~solid)
    if not np.isfinite(u).all():
        raise ValueError("Invalid fluid velocity")
    weight = k - first
    plane = (1 - weight)*u[:, :, 0] + weight*u[:, :, -1]
    return np.ma.array(plane.T, mask=solid.any(axis=2).T), (lo[0], hi[0], lo[1], hi[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plotfile", type=Path, help="plot/pltXXXXX or pltXXXXX")
    parser.add_argument("-o", default="snapshot_xy.png")
    args = parser.parse_args()
    path = args.plotfile
    if not path.is_dir():
        path = Path("plot") / path
    if not (path / "Header").is_file():
        parser.error(f"Cannot find an AMReX plotfile at {path}")
    yt.set_log_level(40)
    plane, extent = snapshot(path)
    fig, ax = plt.subplots(figsize=(13, 3), layout="constrained")
    image = ax.imshow(plane, origin="lower", extent=extent, interpolation="nearest",
                      cmap=plt.get_cmap("inferno").with_extremes(bad="lightgray"))
    ax.set(xlabel="x (m)", ylabel="y (m)",
           title=f"Streamwise velocity at z = 0  ·  {path.name}")
    fig.colorbar(image, ax=ax, label="u (m/s)", pad=0.02)
    fig.savefig(args.o, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
