# redwood_1500/view_psi.py
"""Export sampled element peaks from the saved Hermite displacement field."""

import argparse
import numpy as np
import pyvista as pv
from hex64 import D
from solve import load
from mesh import RESULTS, require

FIELDS = ("von_mises", "compression", "tension", "shear")


def stress_maps(m, v):
    # Odd tensor indices hold physical slopes. Read all 64 supports per brick.
    ids = np.flatnonzero(m.beam)
    values = np.empty((len(ids), 4))
    for start in range(0, len(ids), 2048):
        batch = ids[start : start + 2048]
        i, j, k = [
            6 * np.searchsorted(axis, x)[:, None] + 2 * np.arange(4)
            for axis, x in zip(m.axes, m.lo[batch].T)
        ]
        i, j = i[:, :, None, None], j[:, None, :, None]
        dx = v[i + 1, j, k[:, None, None, :]]
        dy = v[i, j + 1, k[:, None, None, :]]
        dz = v[i, j, k[:, None, None, :] + 1]
        strain = np.stack(
            [
                dx[..., 0],
                dy[..., 1],
                dz[..., 2],
                dy[..., 0] + dx[..., 1],
                dz[..., 1] + dy[..., 2],
                dz[..., 0] + dx[..., 2],
            ],
            axis=-1,
        )
        x, y, z, xy, yz, zx = np.moveaxis(strain @ D.T, -1, 0)
        vm = np.sqrt(
            ((x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2) / 2
            + 3 * (xy**2 + yz**2 + zx**2)
        )
        values[start : start + len(batch)] = np.stack(
            [vm, (-z).clip(0), z.clip(0), abs(yz)], axis=-1
        ).max(axis=(1, 2, 3))
    require(np.isfinite(values).all(), "Invalid stress")
    return ids, values


def export(level):
    mesh, v = load(level)
    ids, values = stress_maps(mesh, v)
    beam = mesh.grid.extract_cells(ids)
    beam.clear_data()
    stub = mesh.grid.extract_cells(~mesh.beam).extract_surface(
        algorithm="dataset_surface"
    )
    stub.clear_data()
    for field, data in zip(FIELDS, values.T):
        beam.cell_data[field] = data
    skin = beam.extract_surface(algorithm="dataset_surface")
    for field, data in zip(FIELDS, values.T):
        p = pv.Plotter(off_screen=True, window_size=(1920, 1080))
        p.set_background("#091321")
        p.add_mesh(
            skin,
            scalars=field,
            preference="cell",
            lighting=False,
            cmap="turbo",
            clim=(0, data.max()),
            scalar_bar_args=dict(
                title="PSI",
                vertical=True,
                position_x=0.86,
                position_y=0.21,
                height=0.6,
                width=0.11,
                color="white",
                label_font_size=22,
                title_font_size=24,
                fmt="%.1f",
            ),
        )
        p.add_mesh(stub, style="wireframe", color="#a5b7ce", opacity=0.13)
        label = {
            "shear": "Shear |YZ|",
            "compression": "Compression ZZ",
            "tension": "Tension ZZ",
            "von_mises": "von Mises",
        }[field]
        p.add_text(
            f"Hex64 1500 lbf   /   D{level}   /   {label}", font_size=20, color="white"
        )
        p.add_text(
            f"64 supports per element   /   Beam peak {data.max():,.2f} PSI   /   Stub excluded",
            position="lower_right",
            font_size=15,
            color="white",
        )
        p.add_axes()
        p.camera_position = [
            (-15, -6 if field == "compression" else 14, -6),
            (2, 4, 5),
            (0, 1, 0),
        ]
        p.reset_camera()
        path = RESULTS / f"D{level}_{field}_psi.png"
        p.show(screenshot=str(path))
        print(path, data.max(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=[1, 2, 3], default=2)
    export(parser.parse_args().level)
