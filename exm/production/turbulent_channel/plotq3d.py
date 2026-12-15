"""Render lower-wall Q isosurfaces colored by instantaneous u/u*."""
import argparse

import numpy as np
import pyvista as pv
from vtkmodules.vtkFiltersCore import vtkFlyingEdges3D

from channel_data import open_channel, velocities


def criterion(velocity, spacing):
    """Q = -tr(grad(u)^2)/2 in (u*/H)^2, omitting the top halo."""
    def derivative(i, j):
        a = velocity[i]
        if j == 1:
            # Odd no-slip extension across the bottom face.
            d = np.empty_like(a[:, :-1])
            d[:, 0] = a[:, 1] + a[:, 0]
            d[:, 1:] = a[:, 2:] - a[:, :-2]
        else:
            a = a[:, :-1]
            d = np.roll(a, -1, axis=j) - np.roll(a, 1, axis=j)
        d /= 2 * spacing[j]
        return d

    q = np.zeros_like(velocity[0, :, :-1])
    for i in range(3):
        q -= 0.5 * derivative(i, i)**2
        for j in range(i):
            q -= derivative(i, j) * derivative(j, i)
    return q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plotfile")
    parser.add_argument("--height", type=float, default=0.5, help="layer depth in H")
    parser.add_argument("--q", type=float, help="positive Q in (u*/H)^2")
    parser.add_argument("-o", default="q_bottom.png")
    args = parser.parse_args()
    ds, (nx, ny, nz), spacing = open_channel(args.plotfile)
    layers = round(args.height / spacing[1])
    if not 2 <= layers <= ny // 2:
        parser.error("Choose at least two cell layers and at most one half-height")
    velocity = velocities(ds, (0, 0, 0), (nx, layers + 1, nz))
    q = criterion(velocity, spacing)
    if not np.isfinite(q).all() or q.max() <= 0:
        parser.error("No valid positive Q surface in this layer")
    level = args.q if args.q is not None else np.percentile(q[q > 0], 95)
    if not max(0, q.min()) < level < q.max():
        parser.error(f"Choose positive --q inside ({q.min():g}, {q.max():g})")
    print(f"Q H^2/u*^2 = {level:g}")

    grid = pv.ImageData(dimensions=q.shape, spacing=spacing, origin=spacing / 2)
    grid["Q"] = q.ravel(order="F")
    grid["u"] = velocity[0, :, :-1].ravel(order="F")
    del velocity, q
    grid.set_active_scalars("Q")
    contour = vtkFlyingEdges3D()
    contour.SetInputData(grid)
    contour.SetValue(0, level)
    contour.InterpolateAttributesOn()
    contour.Update()
    surface = pv.wrap(contour.GetOutput())
    del contour
    lx, height, lz = spacing * grid.dimensions
    del grid
    plot = pv.Plotter(off_screen=True, window_size=(2000, 1400))
    plot.set_background("white")
    wall = pv.Rectangle([(0, 0, 0), (lx, 0, 0), (lx, 0, lz)])
    plot.add_mesh(wall, color="lightgray", lighting=False)
    plot.add_mesh(surface, scalars="u", cmap="inferno", clim=(0, 20),
                  smooth_shading=True, ambient=0.3,
                  scalar_bar_args=dict(title="u / u*", color="black", n_labels=5,
                                       fmt="%.0f", position_x=0.32, width=0.36))
    plot.add_mesh(pv.Box(bounds=(0, lx, 0, height, 0, lz)).outline(), color="gray")
    plot.camera_position = [(-lx*0.55, lx*0.55, lz*2), (lx/2, height/2, lz/2), (0, 1, 0)]
    plot.reset_camera()
    plot.camera.zoom(1.4)
    plot.show(screenshot=args.o)


if __name__ == "__main__":
    main()
