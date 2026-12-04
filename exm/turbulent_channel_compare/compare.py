#!/usr/bin/env python3
"""Compare time- and plane-averaged Cerisse profiles with Coleman et al. DNS."""
import argparse
from io import StringIO
import json
from pathlib import Path
import re
from urllib.request import urlopen

import numpy as np

DNS_URL = (
    "https://tmbwg.github.io/turbmodels/Other_DNS_Data/"
    "Supersonic-channel/M%3D1x5.dist"
)
RE180_URL = "https://www.vremanresearch.nl/Chan180_S4_B3_basic_mean.txt"
NAMES = ("U", "uu", "vv", "ww", "minus_uv")
PUBLISHED = np.array([18.925, 7.438, 0.645, 1.102, 0.697])
WALL_SOUND_SPEED = np.sqrt(1.4 * 8.31446261815324 / 0.02896 * 500)


def table_after(text, heading, columns):
    rows = []
    for line in text.split(heading, 1)[1].splitlines():
        try:
            row = [float(token) for token in line.split()]
        except ValueError:
            row = []
        if len(row) == columns:
            rows.append(row)
        elif rows:
            break
    data = np.asarray(rows)
    if len(rows) < 3 or not np.isfinite(data).all() or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"Invalid Coleman DNS table near {heading}")
    return data


def reference(text):
    means = table_after(text, '"Group I" data', 8)
    stresses = table_after(text, '"Group II.a" data', 7)
    if not np.array_equal(means[:, 0], stresses[:, 0]):
        raise ValueError("Coleman mean and Reynolds stress coordinates differ")
    # Section 3 converts Coleman's bulk-velocity units using a factor of about 16.1.
    raw = np.column_stack((means[:, 4] * 16.1, stresses[:, 1:5] * 16.1**2))
    raw[:, 4] *= -1
    return fold(means[:, 0], raw)


def fold(y, values):
    """Average both halves by linear interpolation at equal wall distances."""
    centers = np.unique(np.round(np.r_[0, 1 - np.abs(y), 1], 13))
    # The wall-normal velocity changes sign when reflecting the upper half.
    profiles = [
        (np.interp(centers - 1, y, field) +
         (-1 if name == "minus_uv" else 1) * np.interp(1 - centers, y, field)) / 2
        for name, field in zip(NAMES, values.T)
    ]
    return centers, np.column_stack(profiles)


def re180_reference(text):
    indices = (0, 1, 2, 3, 51, 52, 53, 54)
    data = np.loadtxt(StringIO(text), comments="%", usecols=indices)
    yp, u, v, w, uu, vv, ww, uv = data.T
    if not np.isfinite(data).all() or np.any(np.diff(yp) <= 0):
        raise ValueError("Invalid Vreman–Kuerten Re180 table")
    values = np.column_stack((u, uu-u*u, vv-v*v, ww-w*w, u*v-uv))
    return np.r_[0, yp/180, 1], np.vstack((np.zeros(5), values, values[-1]))


def plane_moments(ds, velocity_scale):
    if ds.index.max_level != 0:
        raise ValueError(f"{ds} must have one AMR level")
    nx, ny, nz = map(int, ds.domain_dimensions)
    moments = np.zeros((ny, 7))
    counts = np.zeros(ny, dtype=int)
    names = ("Density", "Xmom", "Ymom", "Zmom")
    fields = {name: next(field for field in ds.field_list if field[1] == name)
              for name in names}
    for block in ds.index.grids:
        density = block[fields["Density"]].to_value()
        if not np.isfinite(density).all() or np.any(density <= 0):
            raise ValueError(f"{ds} has nonpositive or nonfinite density")
        u, v, w = [block[fields[name]].to_value() / density / velocity_scale
                   for name in names[1:]]
        start = int(block.get_global_startindex()[1])
        slab = slice(start, start + density.shape[1])
        for column, field in enumerate((u, v, w, u*u, v*v, w*w, u*v)):
            moments[slab, column] += field.sum(axis=(0, 2))
        counts[slab] += density.shape[0] * density.shape[2]
        block.clear_data()
    if np.any(counts != nx * nz) or not np.isfinite(moments).all():
        raise ValueError(f"{ds} has incomplete planes or nonfinite velocity moments")
    return moments / counts[:, None]


def simulation(run, start, end, mach):
    import yt
    from yt.frontends.boxlib.api import BoxlibDataset

    yt.set_log_level(40)
    metadata = run / "run.json"
    if metadata.is_file():
        run_info = json.loads(metadata.read_text())
        if run_info["returncode"] != 0:
            raise ValueError(f"{run} failed; see solver.log")
        if run_info["mach"] != mach:
            raise ValueError(f"{run} was built for a different Mach case")
    velocity_scale = WALL_SOUND_SPEED * (0.01 if mach == "subsonic" else 0.0955)
    samples = []
    for path in sorted(run.glob("plt*")):
        if path.is_dir() and re.fullmatch(r"plt\d+", path.name):
            # Cerisse writes the AMReX native fields in SI. Read raw values.
            ds = BoxlibDataset(str(path))
            time = float(ds.current_time.value)
            h = float(ds.domain_width[1].value) / 2
            time_star = time * velocity_scale / h
            if start - 1e-8 <= time_star <= end + 1e-8:
                samples.append((time_star, plane_moments(ds, velocity_scale)))
    samples.sort(key=lambda item: item[0])
    times = np.asarray([time for time, _ in samples])
    if len(times) < 2 or np.any(np.diff(times) <= 0):
        raise ValueError(f"{run} needs at least two distinct plot times in the averaging window")
    shape = samples[0][1].shape
    if any(value.shape != shape for _, value in samples):
        raise ValueError(f"{run} changes its wall-normal resolution during sampling")
    intervals = np.diff(times)
    # Trapezoidal time integration of the moments, then form Reynolds covariances.
    weights = np.r_[intervals, 0] + np.r_[0, intervals]
    mean = sum(weight * sample[1] for weight, sample in zip(weights, samples)) / weights.sum()
    u, v, w, uu, vv, ww, uv = mean.T
    values = np.column_stack((u, uu-u*u, vv-v*v, ww-w*w, u*v-uv))
    ny = shape[0]
    y = (np.arange(ny) + 0.5) * 2 / ny - 1
    locations, folded = fold(np.r_[-1, y, 1], np.vstack((np.zeros(5), values, np.zeros(5))))
    return times, locations, folded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--mach", choices=["supersonic", "subsonic"], default="supersonic")
    parser.add_argument("--reference", type=Path, help="Local file from the selected DNS database")
    parser.add_argument("--start", type=float, default=50, help="Start in friction time units")
    parser.add_argument("--end", type=float, default=1050, help="End in friction time units")
    parser.add_argument("--min-span", type=float, help="Require this many friction time units")
    parser.add_argument("--max-relative-error", type=float,
                        help="Fail if any of the five published scalar errors exceeds this fraction")
    parser.add_argument("--output", type=Path, default=Path("comparison"))
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    if not np.isfinite([args.start, args.end]).all() or not 0 <= args.start < args.end:
        parser.error("Require finite 0 <= start < end.")
    for limit in (args.min_span, args.max_relative_error):
        if limit is not None and (not np.isfinite(limit) or limit < 0):
            parser.error("Error and span limits must be finite and nonnegative.")
    subsonic = args.mach == "subsonic"
    reference_url = RE180_URL if subsonic else DNS_URL
    dns_label = "Vreman–Kuerten DNS" if subsonic else "Coleman DNS"
    try:
        if args.reference:
            raw = args.reference.read_text()
        else:
            with urlopen(reference_url, timeout=30) as response:
                raw = response.read().decode("ascii")
        dns_y, dns = re180_reference(raw) if subsonic else reference(raw)
        published = (np.r_[18.262, dns[:, 1:].max(axis=0)] if subsonic else PUBLISHED)
        results = [(run, *simulation(run, args.start, args.end, args.mach)) for run in args.runs]
    except (OSError, RuntimeError, ValueError, StopIteration, IndexError) as error:
        parser.exit(2, f"{error}\n")

    args.output.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.output / "dns.csv", np.column_stack((dns_y, dns)), delimiter=",",
               header="distance_over_h," + ",".join(NAMES), comments="")
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
        axes = axes.ravel()
        axes[-1].set_visible(False)
        for column, name in enumerate(NAMES):
            axes[column].plot(dns_y, dns[:, column], "k--", label=dns_label)
            axes[column].set(xlabel="Wall distance / H", ylabel=name)

    failed = False
    reports = []
    for index, (run, times, y, profile) in enumerate(results, 1):
        scalar = np.r_[profile[-1, 0], profile[:, 1:].max(axis=0)]
        relative = np.abs(scalar / published - 1)
        span = times[-1] - times[0]
        if args.min_span is not None and span < args.min_span - 1e-8:
            failed = True
        if args.max_relative_error is not None and np.max(relative) > args.max_relative_error:
            failed = True
        dns_on_grid = np.column_stack([np.interp(y, dns_y, col) for col in dns.T])
        rmse = np.sqrt(np.mean((profile - dns_on_grid)**2, axis=0))
        reports.append(dict(run=str(run), samples=len(times), start=float(times[0]),
                            end=float(times[-1]), scalar=dict(zip(NAMES, scalar)),
                            relative_error=dict(zip(NAMES, relative)),
                            profile_rmse=dict(zip(NAMES, rmse))))
        np.savetxt(args.output / f"profile_{index}.csv", np.column_stack((y, profile)),
                   delimiter=",", header="distance_over_h," + ",".join(NAMES), comments="")
        print(f"{run}: {len(times)} samples, t*={times[0]:.6g}..{times[-1]:.6g}")
        print("  " + ", ".join(f"{n}={v:.4g} ({e:.1%} error)"
                               for n, v, e in zip(NAMES, scalar, relative)))
        if args.plot:
            for column, axis in enumerate(axes[:5]):
                axis.plot(y, profile[:, column], label=run.name)
    if args.plot:
        axes[0].legend()
        fig.savefig(args.output / "profiles.png", dpi=150)

    report = dict(reference=reference_url, reference_file=str(args.reference) if args.reference else None,
                  reference_scalars=dict(zip(NAMES, published)), runs=reports, passed=not failed)
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
