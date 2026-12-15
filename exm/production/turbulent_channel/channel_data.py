"""Read selected cells from single-level Cerisse DNS plotfiles."""
import numpy as np
import yt
from yt.frontends.boxlib.api import BoxlibDataset

# Supersonic channel velocity scale in m/s, as in prob.h.
U_STAR = 0.0955 * np.sqrt(1.4 * 8.31446261815324 / 0.02896 * 500)


def open_channel(path):
    yt.set_log_level(40)
    ds = BoxlibDataset(str(path))
    if ds.index.max_level != 0:
        raise ValueError("Expected a single-level channel plotfile")
    shape = np.asarray(ds.domain_dimensions, dtype=int)
    width = ds.domain_width.to_value()
    return ds, shape, width / (width[1] / 2) / shape


def velocities(ds, start, stop, components="XYZ"):
    """Read a half-open index box in u* units, releasing each yt grid."""
    start, stop = np.asarray(start), np.asarray(stop)
    result = np.full((len(components), *(stop - start)), np.nan, dtype=np.float32)
    fields = {name: (kind, name) for kind, name in ds.field_list}
    for grid in ds.index.grids:
        origin = grid.get_global_startindex()
        lo = np.maximum(start, origin)
        hi = np.minimum(stop, origin + grid.ActiveDimensions)
        if np.any(hi <= lo):
            continue
        src = tuple(map(slice, lo - origin, hi - origin))
        dst = tuple(map(slice, lo - start, hi - start))
        rho = grid[fields["Density"]].to_value()[src]
        if np.any(rho <= 0) or not np.isfinite(rho).all():
            raise ValueError("Invalid density")
        for out, axis in zip(result, components):
            out[dst] = grid[fields[axis + "mom"]].to_value()[src] / rho / U_STAR
        grid.clear_data()
    if not np.isfinite(result).all():
        raise ValueError("Missing or non-finite velocities")
    return result
