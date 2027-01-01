# redwood_1500/view_qoi.py
# Path: view_qoi.py
"""Open individual interactive Hex64 stress convergence maps."""

import argparse
import time
if __package__:
    from .shear_average import checked_pair, checks
else:
    from shear_average import checked_pair, checks
import numpy as np
import pyvista as pv
if __package__:
    from .compare import FIELDS, LIMIT, pair_stamp, qoi_reporting
else:
    from compare import FIELDS, LIMIT, pair_stamp, qoi_reporting
if __package__:
    from .solve import load, hex64
else:
    from solve import load, hex64
if __package__:
    from .mesh import RESULTS, require
else:
    from mesh import RESULTS, require


def maps(level):
    require(hex64.LOAD == 1500 and hex64.PAD_IN == 1 and hex64.K_MAX == .089 * hex64.E,
            "Expected the Redwood 1500 lbf tapered bearing model")
    with checks.result_lock(RESULTS):
        checked_pair(RESULTS, level)
        return _maps(level)


def _maps(level):
    name = f"D{level - 1}_D{level}"
    load(level - 1)
    m, _ = load(level)
    with np.load(RESULTS / (name + ".npz")) as data:
        ids = data["ids"]
        worst = data["worst"]
        counts = data["counts"]
        require(
            data["stamp"] == pair_stamp(level)
            and np.array_equal(ids, np.flatnonzero(m.beam)),
            "Stale or incomplete comparison",
        )
        require(
            np.array_equal(counts[1] > 0, worst > LIMIT) and not np.isnan(worst).any(),
            "Invalid stress changes",
        )
    beam = m.grid.extract_cells(ids)
    beam.clear_data()
    stub = m.grid.extract_cells(~m.beam).extract_surface(algorithm="dataset_surface")
    stub.clear_data()
    return beam, stub, worst, counts


def display(field, level, parts, save):
    beam, stub, worst, counts = parts
    j = FIELDS.index(field)
    failed = worst[:, j] > LIMIT
    values = np.where(counts[0, :, j] > 0, worst[:, j], np.nan)
    key = next(k for k,v in qoi_reporting.PRIMARY.items() if v == field)
    status = qoi_reporting.decision(int(counts[0,:,j].sum()), int(counts[1,:,j].sum()))
    title = f"D{level - 1} to D{level} | {qoi_reporting.LABELS[key]} | {status} (scheduled)"
    p = pv.Plotter(title=title, off_screen=save, window_size=(1500, 930))
    p.set_background("#091321")
    p.enable_depth_peeling(number_of_peels=12, occlusion_ratio=0)
    # Extract each region separately so even a buried failing cluster has a visible shell.
    if (~failed).any():
        good = beam.extract_cells(~failed)
        good.cell_data["change"] = values[~failed]
        skin = good.extract_surface(algorithm="dataset_surface")
        p.add_mesh(
            skin,
            scalars="change",
            preference="cell",
            clim=(0, LIMIT),
            opacity=0.5,
            cmap=["#163dbe", "#008efa", "#12d9ed", "#28da96", "#ff883c", "#f32954"],
            n_colors=256,
            nan_color="#8995ab",
            nan_opacity=0.5,
            lighting=False,
            show_edges=True,
            edge_color="#17324a",
            edge_opacity=0.28,
            scalar_bar_args=dict(
                title="Change (%)",
                vertical=True,
                position_x=0.855,
                position_y=0.22,
                height=0.56,
                width=0.115,
                color="white",
                label_font_size=18,
                title_font_size=18,
                n_labels=5,
                fmt="%.1f",
            ),
        )
    if failed.any():
        yellow = beam.extract_cells(failed).extract_surface(algorithm="dataset_surface")
        yellow.clear_data()
        p.add_mesh(
            yellow, color="#ffff00", opacity=0.5, lighting=False, show_edges=False
        )
    p.add_mesh(stub, style="wireframe", color="#a5b7ce", opacity=0.13)
    p.add_text(title, position="upper_left", font_size=16, color="white")
    p.add_text(
        f"Yellow   > 2%     |     {failed.sum():,} of {len(failed):,} beam elements",
        position="lower_right",
        font_size=14,
        color="yellow",
    )
    p.add_text(
        "Gray = below 3 psi    /    Wireframe = excluded stub",
        position="upper_right",
        font_size=11,
        color="white",
    )
    p.add_axes()
    p.camera_position = [
        (-15, -6 if field == "compression" else 14, -6),
        (2, 4, 5),
        (0, 1, 0),
    ]
    p.reset_camera()
    print(title, "failed beam cells", int(failed.sum()), flush=True)
    if save:
        p.show(screenshot=str(RESULTS / f"D{level - 1}_D{level}_{field}.png"))
    else:
        p.show(interactive_update=True, auto_close=False, full_screen=True)
    return p


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", choices=["all", *FIELDS], nargs="?", default="all")
    parser.add_argument("--level", type=int, choices=[2, 3], default=2)
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    parts = maps(args.level)
    fields = (
        ["shear", "compression", "tension"] if args.field == "all" else [args.field]
    )
    windows = [display(f, args.level, parts, args.save) for f in fields]
    if not args.save:
        while windows:
            for p in windows.copy():
                if not p.render_window or p.iren.interactor.GetDone():
                    p.close()
                    windows.remove(p)
                else:
                    p.iren.process_events()
            time.sleep(0.02)
