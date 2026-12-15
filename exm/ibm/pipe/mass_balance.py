"""Measure discrete fluid mass drift in periodic, stationary single-level pipe runs."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yt
from yt.frontends.boxlib.api import BoxlibDataset


def skew_outflow(grid, fields, fluid, density, dx):
    """Instantaneous outward mass flux in kg/s, following Skew.h::flux_dir_ibm."""
    # The static cylinder has no x-facing crossings. Each y/z face is counted
    # once, with sign positive from the fluid cell into the ghost cell.
    rate = 0.
    for axis, name in [(1, "Ymom"), (2, "Zmom")]:
        side = np.diff(fluid.astype(np.int8), axis=axis)
        left = np.nonzero(side)
        right = list(left)
        right[axis] = right[axis] + 1
        right = tuple(right)
        mom = grid[fields[name]].to_value()
        rl, rr = density[left], density[right]
        if np.any(rl <= 0) or np.any(rr <= 0):
            raise ValueError("Invalid density on a fluid/ghost face")
        flux = 0.25*(rl + rr)*(mom[left]/rl + mom[right]/rr)
        rate -= np.sum(side[left]*flux)*dx.prod()/dx[axis]
    return rate


def sample(path, skew):
    ds = BoxlibDataset(str(path))
    if ds.index.max_level != 0:
        raise ValueError(f"{path}: expected one level")
    fields = {name: (kind, name) for kind, name in ds.field_list}
    grid = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
    marker = grid[fields["sld"]].to_value()
    fluid = marker == 0
    if not np.isfinite(marker).all() or not fluid.any() or not np.all(fluid == fluid[0]):
        raise ValueError(f"{path}: invalid or axially varying fluid mask")
    density = grid[fields["Density"]].to_value()
    rho = density[fluid]
    mom = grid[fields["Xmom"]].to_value()[fluid]
    if not np.isfinite(rho).all() or rho.min() <= 0 or not np.isfinite(mom).all():
        raise ValueError(f"{path}: invalid fluid state")
    u = mom/rho
    dx = ds.domain_width.to_value()/ds.domain_dimensions
    mass = rho.sum(dtype=np.float64)*dx.prod()
    geometry = (fluid.shape, tuple(ds.domain_left_edge.to_value()), tuple(dx), fluid[0].tobytes())
    values = (float(ds.current_time), mass, rho.min(), rho.max(), u.min(), u.max())
    if skew:
        values += (skew_outflow(grid, fields, fluid, density, dx),)
    return geometry, values


def history(folder, skew=False):
    files = sorted((int(p.name[3:]), p) for p in folder.glob("plt*")
                   if p.name[3:].isdigit() and (p/"Header").is_file())
    if not files or files[0][0] != 0:
        raise ValueError(f"{folder}: include plt00000 for the initial mass")
    rows = []
    for step, path in files:
        geom, values = sample(path, skew)
        if not rows:
            initial = geom
        if geom != initial:
            raise ValueError(f"{path}: mesh or fluid mask changed")
        rows.append((step, *values))
    data = np.array(rows)
    if np.any(np.diff(data[:, 1]) <= 0):
        raise ValueError(f"{folder}: non-increasing times, check for mixed runs")
    drift = 100*(data[:, 2]/data[0, 2]-1)
    return np.column_stack((data, drift))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", nargs="+", type=Path, help="directories containing pltXXXXX")
    parser.add_argument("-o", type=Path, default=Path("mass_balance"), help="output prefix")
    parser.add_argument("--skew-flux", action="store_true",
                        help="only for nondissipative Skew runs: estimate outward IBM mass flux")
    args = parser.parse_args()
    yt.set_log_level(40)
    runs = {str(folder): history(folder, args.skew_flux) for folder in args.folders}
    common = min(data[-1, 1] for data in runs.values())
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 6), layout="constrained")
    print(f"Last common time {common:.8g} s (linear interpolation between outputs)")
    with open(str(args.o)+".csv", "w", newline="") as out:
        writer = csv.writer(out)
        columns = ["run", "step", "time_s", "mass_kg", "rho_min", "rho_max",
                   "ux_min_m_s", "ux_max_m_s"]
        if args.skew_flux:
            columns.append("skew_ibm_outflow_kg_s")
        writer.writerow(columns + ["mass_change_pct"])
        for name, data in runs.items():
            for step, *row in data:
                writer.writerow([name, int(step), *row])
            t, mass, change = data[:, 1], data[:, 2], data[:, -1]
            print(f"{name}: M0={mass[0]:.9g} kg, change at common time "
                  f"{np.interp(common,t,change):+.6g}%, last {change[-1]:+.6g}% at {t[-1]:.8g} s")
            axes[0].plot(t*1000, change, ".-", label=name)
            axes[1].plot(t*1000, data[:, 6], ".-", label=name)
    axes[0].set_ylabel("Fluid mass change (%)")
    axes[0].axhline(0, color="0.5", lw=0.8)
    axes[0].legend()
    axes[1].set(xlabel="Physical time (ms)", ylabel="Maximum axial velocity (m/s)")
    for ax in axes:
        ax.grid(alpha=.2)
    fig.savefig(str(args.o)+".png", dpi=180)


if __name__ == "__main__":
    main()
