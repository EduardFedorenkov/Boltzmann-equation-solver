#!/usr/bin/env python3
"""Build plots for one_grid_solver result directories."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm


REQUIRED_RUN_FILES = ("metadata.json", "velocity_grid.csv", "diagnostics.csv", "snapshots.csv")


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot diagnostics and 3D velocity-distribution slices."
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=Path("results/one_grid_solver"),
        help="Directory containing run_* subdirectories.",
    )
    parser.add_argument(
        "--run",
        type=Path,
        help="Specific run directory. Overrides --results-dir auto-selection.",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Open plot windows in addition to saving PNG files.",
    )
    parser.add_argument(
        "--distribution-shading",
        choices=("flat", "interp"),
        default="interp",
        help="MATLAB-like shading for distribution panels (default: interp).",
    )
    parser.add_argument(
        "--distribution-cmap",
        choices=("turbo", "inferno", "plasma", "viridis"),
        default="turbo",
        help="Color map for distribution panels (default: turbo).",
    )
    parser.add_argument(
        "--distribution-scale",
        choices=("log", "linear"),
        default="linear",
        help="Color scale for distribution panels (default: linear).",
    )
    parser.add_argument(
        "--relative-error-shading",
        choices=("flat", "interp"),
        default="interp",
        help="MATLAB-like shading for relative-error panels (default: interp).",
    )
    parser.add_argument("--dpi", type=int, default=160, help="Output image resolution.")
    return parser.parse_args()


def is_valid_run(path: Path) -> bool:
    return (
        path.is_dir()
        and all((path / name).is_file() for name in REQUIRED_RUN_FILES)
        and (path / "diagnostics.csv").stat().st_size > 0
        and (path / "snapshots.csv").stat().st_size > 0
    )


def is_complete_run(path: Path) -> bool:
    if not is_valid_run(path):
        return False
    try:
        metadata = read_metadata(path)
        diagnostics = pd.read_csv(path / "diagnostics.csv", usecols=["step"])
        return not diagnostics.empty and int(diagnostics["step"].max()) == int(metadata["time_steps"])
    except (KeyError, OSError, TypeError, ValueError, pd.errors.ParserError):
        return False


def select_run(results_dir: Path, requested_run: Path | None) -> Path:
    if requested_run is not None:
        run = requested_run.resolve()
        if not is_valid_run(run):
            raise ValueError(f"Not a valid result directory: {run}")
        return run

    valid_candidates = sorted(
        (path for path in results_dir.resolve().glob("run_*") if is_valid_run(path)),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    if not valid_candidates:
        raise FileNotFoundError(f"No valid run directories found in {results_dir}")
    return next((path for path in valid_candidates if is_complete_run(path)), valid_candidates[0])


def read_metadata(run: Path) -> dict:
    with (run / "metadata.json").open(encoding="utf-8") as stream:
        return json.load(stream)


def save_figure(figure: plt.Figure, path: Path, dpi: int) -> None:
    figure.savefig(path, dpi=dpi, bbox_inches="tight")


def plot_diagnostics(run: Path, output_dir: Path, dpi: int) -> list[Path]:
    data = pd.read_csv(run / "diagnostics.csv")
    if data.empty:
        raise ValueError(f"Diagnostics are empty in {run}")

    written: list[Path] = []

    figure, axes = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
    temperature_error = data["temperature_relative_error"].where(
        data["temperature_relative_error"] > 0.0
    )
    density_error = data["density_relative_error"].where(
        data["density_relative_error"] > 0.0
    )
    axes[0].semilogy(
        data["time_s"],
        temperature_error,
        label="Temperature",
    )
    axes[0].semilogy(
        data["time_s"],
        density_error,
        label="Density",
    )
    axes[0].set_ylabel("Relative error")
    axes[0].set_title("Conservation errors")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend()

    for column, label in (
        ("mean_velocity_x_cm_s", r"$u_x$"),
        ("mean_velocity_y_cm_s", r"$u_y$"),
        ("mean_velocity_z_cm_s", r"$u_z$"),
    ):
        axes[1].plot(data["time_s"], data[column], label=label)
    axes[1].set_xlabel("Time, s")
    axes[1].set_ylabel("Mean velocity, cm/s")
    axes[1].set_title("Mean velocity")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    figure.tight_layout()
    path = output_dir / "diagnostics.png"
    save_figure(figure, path, dpi)
    written.append(path)

    error = data.dropna(subset=["distribution_mean_relative_error"])
    if not error.empty:
        figure, axis = plt.subplots(figsize=(9, 4.8))
        axis.plot(error["time_s"], error["distribution_mean_relative_error"], marker="o")
        axis.set_xlabel("Time, s")
        axis.set_ylabel("Mean relative error")
        axis.set_title("Difference from equilibrium distribution")
        axis.grid(True, alpha=0.3)
        figure.tight_layout()
        path = output_dir / "distribution_error.png"
        save_figure(figure, path, dpi)
        written.append(path)

    return written


def select_evolution_snapshots(snapshots: pd.DataFrame, quantity: str) -> pd.DataFrame:
    available = snapshots[snapshots["quantity"] == quantity]
    if available.empty:
        return available
    available = available.sort_values("step").reset_index(drop=True)
    indices = np.rint(np.linspace(0, len(available) - 1, min(9, len(available)))).astype(int)
    return available.iloc[np.unique(indices)].reset_index(drop=True)


def load_cube(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    data = pd.read_csv(path)
    required = {"ix", "iy", "iz", "vx_cm_s", "vy_cm_s", "vz_cm_s", "value"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing columns in {path}: {sorted(missing)}")

    nx = int(data["ix"].max()) + 1
    ny = int(data["iy"].max()) + 1
    nz = int(data["iz"].max()) + 1
    expected_rows = nx * ny * nz
    if len(data) != expected_rows:
        raise ValueError(f"Expected {expected_rows} cube rows in {path}, got {len(data)}")

    ordered = data.sort_values(["iz", "iy", "ix"])
    cube = ordered["value"].to_numpy().reshape(nz, ny, nx)
    vx = data.drop_duplicates("ix").sort_values("ix")["vx_cm_s"].to_numpy()
    vy = data.drop_duplicates("iy").sort_values("iy")["vy_cm_s"].to_numpy()
    vz = data.drop_duplicates("iz").sort_values("iz")["vz_cm_s"].to_numpy()
    return vx, vy, vz, cube


def color_settings(values: np.ndarray, logarithmic: bool, cmap: str = "viridis") -> dict:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise ValueError("Snapshot contains no finite values")
    if logarithmic:
        positive = finite[finite > 0.0]
        if positive.size and positive.max() > positive.min():
            return {"norm": LogNorm(vmin=positive.min(), vmax=positive.max()), "cmap": cmap}
    return {"vmin": finite.min(), "vmax": finite.max(), "cmap": cmap}


def plot_snapshot_evolution(
    run: Path,
    output_dir: Path,
    snapshots: pd.DataFrame,
    quantity: str,
    metadata: dict,
    dpi: int,
    distribution_shading: str,
    distribution_cmap: str,
    distribution_scale: str,
    relative_error_shading: str,
) -> Path:
    loaded: list[tuple[pd.Series, np.ndarray, np.ndarray, np.ndarray]] = []
    all_slices: list[np.ndarray] = []
    for _, snapshot in snapshots.iterrows():
        vx, vy, vz, cube = load_cube(run / Path(snapshot["file"]))
        iz = int(np.argmin(np.abs(vz)))
        slice_vz0 = cube[iz, :, :]
        loaded.append((snapshot, vx, vy, slice_vz0))
        all_slices.append(slice_vz0)

    settings = color_settings(
        np.concatenate([values.ravel() for values in all_slices]),
        logarithmic=quantity == "distribution" and distribution_scale == "log",
        cmap=distribution_cmap if quantity == "distribution" else "viridis",
    )
    figure, axes = plt.subplots(3, 3, figsize=(13, 12), constrained_layout=True)
    flat_axes = axes.ravel()
    image = None

    for index, (snapshot, vx, vy, values) in enumerate(loaded):
        axis = flat_axes[index]
        selected_shading = (
            distribution_shading
            if quantity == "distribution"
            else relative_error_shading
        )
        matplotlib_shading = "nearest" if selected_shading == "flat" else "gouraud"
        plot_values = values
        if quantity == "distribution" and distribution_scale == "log":
            plot_values = np.where(values > 0.0, values, settings["norm"].vmin)
        image = axis.pcolormesh(
            vx,
            vy,
            plot_values,
            shading=matplotlib_shading,
            **settings,
        )
        axis.set_title(f"step {int(snapshot['step'])}, t={snapshot['time_s']:.3e} s")
        axis.set_aspect("equal")
        if index // 3 == 2:
            axis.set_xlabel(r"$v_x$, cm/s")
        if index % 3 == 0:
            axis.set_ylabel(r"$v_y$, cm/s")

    for axis in flat_axes[len(loaded):]:
        axis.set_visible(False)

    label = "Distribution function" if quantity == "distribution" else "Symmetric relative error"
    figure.colorbar(image, ax=flat_axes.tolist(), label=label, shrink=0.85)
    figure.suptitle(
        f"{label} evolution at $v_z=0$; backend: "
        f"{metadata.get('numerical_backend', 'unknown')}"
    )

    path = output_dir / f"{quantity}_evolution_vz0.png"
    save_figure(figure, path, dpi)
    return path


def main() -> int:
    arguments = parse_arguments()
    run = select_run(arguments.results_dir, arguments.run)
    metadata = read_metadata(run)
    snapshots = pd.read_csv(run / "snapshots.csv")
    output_dir = run / "plots"
    output_dir.mkdir(exist_ok=True)

    written = plot_diagnostics(run, output_dir, arguments.dpi)
    for quantity in ("distribution", "relative_error"):
        selected = select_evolution_snapshots(snapshots, quantity)
        if not selected.empty:
            written.append(
                plot_snapshot_evolution(
                    run,
                    output_dir,
                    selected,
                    quantity,
                    metadata,
                    arguments.dpi,
                    arguments.distribution_shading,
                    arguments.distribution_cmap,
                    arguments.distribution_scale,
                    arguments.relative_error_shading,
                )
            )

    print(f"Run: {run}")
    for path in written:
        print(f"Created: {path}")

    if arguments.show:
        plt.show()
    else:
        plt.close("all")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
