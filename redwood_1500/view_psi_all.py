# redwood_1500/view_psi.py
"""Export sampled element peaks from the saved Hermite displacement field."""

import argparse
import numpy as np
import pyvista as pv
if __package__:
    from .hex64 import D
else:
    from hex64 import D
if __package__:
    from .solve import load, hex64
else:
    from solve import load, hex64
if __package__:
    from .mesh import RESULTS, require
else:
    from mesh import RESULTS, require

FIELDS = ("von_mises", "compression", "tension", "shear_yz", "shear_xz")


def stress_maps(m, v):
    if __package__:
        from .compare import local, tensor
    else:
        from compare import local, tensor
    ids = np.flatnonzero(m.beam)
    values = np.empty((len(ids), 5))
    widths, index = np.unique(m.h[ids], axis=0, return_inverse=True)
    for group, h in enumerate(widths):
        plan = tensor.factors(h, np.zeros(3), h)
        rows = np.flatnonzero(index.ravel() == group)
        for start in range(0, len(rows), 64):
            batch = rows[start:start+64]
            stress = tensor.primary(local(m, v, ids[batch]), plan)
            require(stress.shape == (len(batch), 1387, 6), "Incomplete PSI samples")
            x, y, z, xy, yz, zx = np.moveaxis(stress, -1, 0)
            vm = np.sqrt(((x-y)**2 + (y-z)**2 + (z-x)**2)/2 + 3*(xy**2+yz**2+zx**2))
            values[batch] = np.stack([vm, (-z).clip(0), z.clip(0), abs(yz), abs(zx)], axis=-1).max(1)
    require(np.isfinite(values).all(), "Invalid stress")
    return ids, values


def export(level, save=False):
    import os
    from pathlib import Path
    if __package__:
        from . import compare, mesh as mesh_module, solve
    else:
        import compare, mesh as mesh_module, solve
    global RESULTS
    if os.environ.get("FEM_HEX64_OUTPUT_ROOT"):
        RESULTS = Path(os.environ["FEM_HEX64_OUTPUT_ROOT"]) / "redwood_1500" / ("yz_refined" if mesh_module.REFINED else "original")
        require(RESULTS.is_absolute() and RESULTS.is_dir(), "Invalid results directory")
        compare.RESULTS = mesh_module.RESULTS = solve.RESULTS = RESULTS
    require(hex64.LOAD == 1500 and hex64.PAD_IN == 1 and hex64.K_MAX == .089 * hex64.E,
            "Expected the Redwood 1500 lbf tapered bearing model")
    mesh, v = compare.load(level)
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
        p = pv.Plotter(off_screen=save, window_size=(1920, 1080))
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
            "shear_yz": "Shear |YZ|",
            "shear_xz": "Shear |XZ|",
            "compression": "Compression ZZ",
            "tension": "Tension ZZ",
            "von_mises": "von Mises",
        }[field]
        p.add_text(
            f"Hex64 {hex64.LOAD:g} lbf   /   D{level}   /   {label}", font_size=20, color="white"
        )
        p.add_text(
            f"1,387 samples per element   /   Beam peak {data.max():,.2f} PSI   /   Stub excluded",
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
    parser.add_argument("--save", action="store_true", help="Export PNGs instead of interactive windows")
    args = parser.parse_args()
    export(args.level, args.save)
