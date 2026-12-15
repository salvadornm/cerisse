"""Average uniformly spaced, single-level pipe plotfiles after startup."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yt
from yt.frontends.boxlib.api import BoxlibDataset

R, UB, RE, RET = 0.05, 35., 5300., 180.3
NU = 2*R*UB/RE
UT = RET*NU/R


def read(path):
    ds = BoxlibDataset(str(path))
    shape = np.array(ds.domain_dimensions)
    if ds.index.max_level or not np.allclose(ds.domain_left_edge.to_value(), [0, -.06, -.06]) or not np.allclose(
            ds.domain_right_edge.to_value(), [.75, .06, .06]):
        raise ValueError(f"{path}: expected the single-level pipe geometry")
    fields = {name: (kind, name) for kind, name in ds.field_list}
    names = ["sld", "Density", "Xmom", "pressure"]
    data = np.full((len(names), *shape), np.nan)
    for grid in ds.index.grids:
        lo = grid.get_global_startindex()
        sl = tuple(map(slice, lo, lo + grid.ActiveDimensions))
        for arr, name in zip(data, names):
            arr[sl] = grid[fields[name]].to_value()
        grid.clear_data()
    mask, rho, mom, p = data
    fluid = mask == 0
    if not np.all(fluid == fluid[0]) or not np.isfinite(mask).all():
        raise ValueError(f"{path}: nonuniform axial fluid mask or missing cells")
    if not np.isfinite(data[:, fluid]).all() or np.any(rho[fluid] <= 0):
        raise ValueError(f"{path}: invalid flow state")
    inside = fluid[0]
    return float(ds.current_time), inside, mom[:, inside]/rho[:, inside], mom[:, inside], p[:, inside]


def ring_variance(r, mean, square):
    """Remove the mean at each distinct radius before pooling in wider bins."""
    # Round off coordinate noise between symmetry-related Cartesian cells.
    _, ring = np.unique(r.round(12), return_inverse=True)
    counts = np.bincount(ring)
    first = np.bincount(ring, weights=mean) / counts
    second = np.bincount(ring, weights=square) / counts
    return np.maximum(0, second - first**2)[ring]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["periodic", "developing"])
    parser.add_argument("plots", nargs="*", type=Path, help="explicit plotfile paths")
    parser.add_argument("--plot-dir", type=Path, default=Path("plot"))
    parser.add_argument("--start", type=int, default=0, help="first step, inclusive")
    parser.add_argument("--end", type=int, help="last step, inclusive")
    parser.add_argument("--dns", nargs="?", type=Path,
                        const=Path(__file__).with_name("Pipe_profiles_Retau180.dat"),
                        help="compare with DNS-A, optionally giving a local file")
    parser.add_argument("-o", type=Path, help="output filename prefix")
    args = parser.parse_args()
    if args.dns and args.case != "periodic":
        parser.error("The fully developed DNS profile applies to the periodic case")
    if args.dns and not args.dns.is_file():
        parser.error("Download the DNS profile first (see README) or supply --dns PATH")
    if args.plots and (args.start or args.end is not None):
        parser.error("Choose explicit plotfiles or a step range")
    if not args.plots:
        stem = "plt" if args.case == "periodic" else "developing_plt"
        for path in args.plot_dir.glob(stem + "*"):
            suffix = path.name[len(stem):]
            if suffix.isdigit() and (path / "Header").is_file():
                step = int(suffix)
                if step >= args.start and (args.end is None or step <= args.end):
                    args.plots.append(path)
        args.plots.sort(key=lambda path: int(path.name[len(stem):]))
        if not args.plots:
            parser.error(f"No {stem} plotfiles in {args.plot_dir} within the requested range")
    print(f"Reading {len(args.plots)} plotfiles: {args.plots[0]} ... {args.plots[-1]}")
    yt.set_log_level(40)
    prefix = str(args.o or args.case)
    times, history = [], []
    for path in args.plots:
        t, mask, u, mom, p = read(path)
        if not times:
            inside = mask
            total = np.zeros((2, *u.shape))
            flux = np.zeros(u.shape[0])
            pressure = np.zeros_like(flux)
        if not np.array_equal(mask, inside) or total[0].shape != u.shape:
            parser.error("Plotfiles have different grids or fluid masks")
        times.append(t)
        history.append([t, u.mean(), u.mean()*2*R/NU, mom.mean()])
        total[0] += u
        total[1] += u*u
        flux += mom.mean(axis=1)
        pressure += p.mean(axis=1)
    if len(times) == 1:
        print("Single snapshot: no time averaging. RMS includes spatial variations.")
    else:
        dt = np.diff(sorted(times))
        if min(dt) <= 0 or not np.allclose(dt, dt[0], atol=1e-14):
            parser.error("Use distinct, evenly spaced snapshots")
    duration = (max(times)-min(times))*UB/0.75
    print(f"Sample duration: {duration:.3f} nominal pipe flow-through times")
    if duration < 1:
        print("Short sample: use for diagnostics only. Check convergence over longer windows.")
    np.savetxt(prefix+"_history.csv", sorted(history), delimiter=",",
               header="time_s,Ub_m_s,Re_b,mean_rho_u", comments="")
    mean, square = total / len(times)
    flux /= len(times)
    pressure /= len(times)
    y, z = [((np.arange(n)+0.5)/n-0.5)*0.12 for n in inside.shape]
    # The inscribed 128-gon differs from the circle by at most its sagitta.
    # Check every cell outside this narrow band, including the pipe axis.
    radial_grid = np.hypot(y[:, None], z[None, :]) / R
    wrong = ((radial_grid < np.cos(np.pi/128)) & ~inside) | ((radial_grid > 1) & inside)
    if wrong.any():
        raise ValueError(f"Incorrect IBM classification at {wrong.sum()} cells per section")
    print(f"Fluid cells per section: {inside.sum()}, "
          f"disagreements with circle: {np.count_nonzero(inside != (radial_grid < 1))}")
    r = radial_grid[inside]
    area = inside.mean()*0.12**2
    print(f"Area error {100*(area/(np.pi*R**2)-1):+.3f}%, "
          f"Ub = {mean.mean():.5g} m/s, Re_b = {mean.mean()*2*R/NU:.5g}")
    print(f"Axial mass-flow range / mean = {np.ptp(flux)/flux.mean():.3%}")
    x = (np.arange(len(flux))+.5)*7.5/len(flux)
    np.savetxt(prefix+"_axial.csv", np.c_[x, flux*area, pressure, mean.mean(axis=1)],
               delimiter=",", header="x_D,mdot_kg_s,p_Pa,Ub_m_s", comments="")
    bins = np.minimum((20*r).astype(int), 19)
    counts = np.bincount(bins, minlength=20)
    keep = counts > 0

    def radial(values):
        return np.bincount(bins, weights=values, minlength=20)[keep]/counts[keep]

    radius = radial(r)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    fig.suptitle(f"{args.case.capitalize()} pipe · {len(times)} snapshot(s) · "
                 f"t Uref/D = {min(times)*UB/(2*R):.3g} to {max(times)*UB/(2*R):.3g}")
    rows = []
    if args.case == "periodic":
        # At equilibrium and rho = rho0, the imposed force balances wall shear.
        f = 8*(UT/mean.mean())**2
        print(f"Force-based Darcy f = {f:.6f} (equilibrium estimate), DNS 0.03700")
        stations = [("Cerisse", np.ones_like(x, dtype=bool), -1)]
        scale = UT
        coord = (1-radius)*RET
        if args.dns:
            yp, up, var = np.loadtxt(args.dns, comments="%", usecols=(0, 1, 3), unpack=True)
            if np.any(np.diff(yp) <= 0) or np.any(var < 0) or not 170 < yp[-1] < 181:
                parser.error("Expected the Retau180 DNS profile")
            for ax, values in zip(axes, (up, np.sqrt(var))):
                ax.plot(yp, values, "k--", label="DNS-A")
    else:
        stations = [(f"x/D = {s:g}", abs(x-s) <= .1, s) for s in (.5, 2, 4, 6, 7)]
        scale = UB
        coord = radius

    for label, selection, station in stations:
        local_mean = mean[selection].mean(axis=0)
        local_square = square[selection].mean(axis=0)
        avg = radial(local_mean)
        rms = np.sqrt(radial(ring_variance(r, local_mean, local_square)))
        rows.extend(zip(np.full(len(avg), station), radius, avg, rms))
        for ax, values in zip(axes, (avg, rms)):
            ax.plot(coord, values/scale, ".-", label=label)
        if args.dns:
            valid = (coord >= yp[0]) & (coord <= yp[-1])
            points = coord[valid]
            comparison = np.column_stack((points, avg[valid]/scale, np.interp(points, yp, up),
                                          rms[valid]/scale, np.interp(points, yp, np.sqrt(var))))
            np.savetxt(prefix+"_dns.csv", comparison[np.argsort(points)], delimiter=",",
                       header="y_plus,U_plus,DNS_U_plus,u_rms_plus,DNS_u_rms_plus", comments="")
            for name, values, ref in [("U+", avg, up), ("u_rms+", rms, np.sqrt(var))]:
                diff = values[valid]/scale - np.interp(coord[valid], yp, ref)
                print(f"{name} RMS error over {valid.sum()} overlapping bins: "
                      f"{np.sqrt(np.mean(diff**2)):.4g}")
    for ax, quantity in zip(axes, ("Mean axial velocity", "Axial RMS")):
        ax.set(xlabel="y+" if args.case == "periodic" else "r/R",
               ylabel=quantity + (" / uτ" if args.case == "periodic" else " / Uref"))
        ax.grid(alpha=.2)
        ax.legend()
    np.savetxt(prefix+"_profiles.csv", rows, delimiter=",",
               header="x_D_minus1_for_all,r_R,U_m_s,u_rms_m_s", comments="")
    fig.savefig(prefix+".png", dpi=180)
    print(f"Saved {prefix}.png")


if __name__ == "__main__":
    main()
