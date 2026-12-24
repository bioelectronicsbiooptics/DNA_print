#!/usr/bin/env python3
# pyright: reportMissingImports=false
# /// script
# requires-python = ">=3.11,<3.13"
# dependencies = [
#   "colour-science==0.4.7",
#   "matplotlib==3.11.1",
#   "numpy==2.5.2",
# ]
# ///
"""Reproducible UV–vis-to-CIE analysis for paired DNA-containing colour inks.

The raw UV–vis export contains five source colour labels (black, purple, blue,
red, and yellow), each measured before and after DNA incorporation. Source
labels are retained verbatim; this script does not silently reinterpret blue as
cyan or red as magenta.

Outputs
-------
results/tables/cie_coordinates_D65_2deg.csv
results/tables/original_vs_DNA_pairwise_metrics.csv
results/tables/uvvis_input_inventory.csv
results/figures/UVVis_absorbance_original_vs_DNA_v01.{png,pdf,svg}
results/figures/CIE1931_chromaticity_D65_2deg_original_vs_DNA_v01.{png,pdf,svg}
results/run_metadata.json
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import sys
import warnings
from pathlib import Path
from typing import Any

# Stabilize timestamps embedded by supported rendering backends when the caller
# has not supplied its own reproducible-build epoch.
os.environ.setdefault("SOURCE_DATE_EPOCH", "1786492800")

# colour-science warns when optional APIs such as SciPy are absent. This workflow
# uses only its NumPy-backed colourimetry functions.
warnings.filterwarnings(
    "ignore", message='"SciPy" related API features are not available.*'
)

import numpy as np
import colour
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = PACKAGE_ROOT / "data" / "raw" / "Export_Data_color_ink.csv"
DEFAULT_OUTPUT = PACKAGE_ROOT / "results"

VISIBLE_LO = 380.0
VISIBLE_HI = 780.0
OBSERVER = "CIE 1931 2 Degree Standard Observer"
ILLUMINANT = "D65"
METHOD = "ASTM E308"
EXPECTED_COLOURS = ("black", "purple", "blue", "red", "yellow")
EXPECTED_SAMPLES = tuple(
    f"{colour_name} {formulation}"
    for colour_name in EXPECTED_COLOURS
    for formulation in ("original", "dna")
)

PAIR_STYLES = {
    "black": ("#252525", "#999999"),
    "purple": ("#6a0dad", "#b070d0"),
    "blue": ("#1558b0", "#6fa7e8"),
    "red": ("#cf1717", "#f06d6d"),
    "yellow": ("#d7a800", "#f7dd58"),
}

CMFS = colour.MSDS_CMFS[OBSERVER]
D65_SD = colour.SDS_ILLUMINANTS[ILLUMINANT]
D65_XY = np.asarray(colour.CCS_ILLUMINANTS[OBSERVER][ILLUMINANT], dtype=float)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_uvvis_export(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Read paired wavelength/absorbance columns from the Cary CSV export."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    if len(rows) < 3:
        raise ValueError(f"UV–vis export has fewer than three rows: {path}")

    headers = rows[0]
    output: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for column in range(0, len(headers) - 1, 2):
        name = headers[column].strip().lower()
        if not name:
            continue
        points: list[tuple[float, float]] = []
        for row in rows[2:]:
            if column + 1 >= len(row):
                continue
            try:
                wavelength = float(row[column])
                absorbance = float(row[column + 1])
            except ValueError:
                continue
            if math.isfinite(wavelength) and math.isfinite(absorbance):
                points.append((wavelength, absorbance))
        if not points:
            raise ValueError(f"No numeric spectrum found for {name!r}")
        points.sort(key=lambda item: item[0])
        wavelengths = np.asarray([item[0] for item in points], dtype=float)
        absorbance = np.asarray([item[1] for item in points], dtype=float)
        if len(np.unique(wavelengths)) != len(wavelengths):
            raise ValueError(f"Duplicate wavelengths found for {name!r}")
        output[name] = wavelengths, absorbance

    missing = sorted(set(EXPECTED_SAMPLES) - set(output))
    extras = sorted(set(output) - set(EXPECTED_SAMPLES))
    if missing or extras:
        raise ValueError(f"Unexpected sample identity: missing={missing}; extras={extras}")
    return output


def visible_spectrum(
    wavelengths: np.ndarray, absorbance: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    keep = (wavelengths >= VISIBLE_LO) & (wavelengths <= VISIBLE_HI)
    wl = wavelengths[keep]
    values = absorbance[keep]
    if len(wl) < 2:
        raise ValueError("Fewer than two values remained in the 380–780 nm range")
    spacing = np.diff(wl)
    if not np.allclose(spacing, 1.0, rtol=0.0, atol=1e-12):
        raise ValueError(f"Expected 1 nm spacing; observed {np.unique(spacing)}")
    return wl, values


def spectrum_to_colourimetry(
    wavelengths: np.ndarray, absorbance: np.ndarray
) -> dict[str, float]:
    """Convert decadic absorbance to D65/2° XYZ, xy, and CIELAB."""
    transmittance = np.power(10.0, -absorbance)
    distribution = colour.SpectralDistribution(
        dict(zip(wavelengths.tolist(), transmittance.tolist()))
    )
    xyz = np.asarray(
        colour.sd_to_XYZ(
            distribution,
            cmfs=CMFS,
            illuminant=D65_SD,
            method=METHOD,
        ),
        dtype=float,
    )
    xy = np.asarray(colour.XYZ_to_xy(xyz), dtype=float)
    lab = np.asarray(colour.XYZ_to_Lab(xyz / 100.0, illuminant=D65_XY), dtype=float)
    chroma = float(math.hypot(lab[1], lab[2]))
    hue = float(math.degrees(math.atan2(lab[2], lab[1])) % 360.0)
    return {
        "X": float(xyz[0]),
        "Y": float(xyz[1]),
        "Z": float(xyz[2]),
        "x": float(xy[0]),
        "y": float(xy[1]),
        "L_star": float(lab[0]),
        "a_star": float(lab[1]),
        "b_star": float(lab[2]),
        "C_star_ab": chroma,
        "h_ab_degrees": hue,
    }


def sample_display_label(sample: str) -> str:
    colour_name, formulation = sample.split()
    base = colour_name.capitalize()
    return f"{base} ink" if formulation == "original" else f"DNA in {base} ink"


def build_tables(
    spectra: dict[str, tuple[np.ndarray, np.ndarray]]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    coordinates: list[dict[str, Any]] = []
    inventory: list[dict[str, Any]] = []
    visible: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    for sample in EXPECTED_SAMPLES:
        full_wl, full_abs = spectra[sample]
        wl, absorbance = visible_spectrum(full_wl, full_abs)
        visible[sample] = wl, absorbance
        colour_name, formulation = sample.split()
        coordinates.append(
            {
                "sample": sample,
                "source_colour_label": colour_name,
                "formulation": formulation,
                "display_label": sample_display_label(sample),
                **spectrum_to_colourimetry(wl, absorbance),
            }
        )
        inventory.append(
            {
                "sample": sample,
                "full_point_count": len(full_wl),
                "full_wavelength_min_nm": float(full_wl.min()),
                "full_wavelength_max_nm": float(full_wl.max()),
                "analysis_point_count": len(wl),
                "analysis_wavelength_min_nm": float(wl.min()),
                "analysis_wavelength_max_nm": float(wl.max()),
                "analysis_interval_nm": float(np.diff(wl)[0]),
                "analysis_absorbance_min": float(absorbance.min()),
                "analysis_absorbance_max": float(absorbance.max()),
            }
        )

    by_sample = {row["sample"]: row for row in coordinates}
    pairwise: list[dict[str, Any]] = []
    for colour_name in EXPECTED_COLOURS:
        original_name = f"{colour_name} original"
        dna_name = f"{colour_name} dna"
        original = by_sample[original_name]
        dna = by_sample[dna_name]
        wl_original, abs_original = visible[original_name]
        wl_dna, abs_dna = visible[dna_name]
        if not np.array_equal(wl_original, wl_dna):
            raise ValueError(f"Wavelength grids differ for {colour_name}")

        lab_original = np.asarray(
            [original["L_star"], original["a_star"], original["b_star"]], dtype=float
        )
        lab_dna = np.asarray(
            [dna["L_star"], dna["a_star"], dna["b_star"]], dtype=float
        )
        delta_e = float(np.linalg.norm(lab_dna - lab_original))
        delta_l = float(lab_dna[0] - lab_original[0])
        delta_c = float(dna["C_star_ab"] - original["C_star_ab"])
        delta_h = float(math.sqrt(max(0.0, delta_e**2 - delta_l**2 - delta_c**2)))
        peak_original = int(np.argmax(abs_original))
        peak_dna = int(np.argmax(abs_dna))

        pairwise.append(
            {
                "source_colour_label": colour_name,
                "original_sample": original_name,
                "dna_sample": dna_name,
                "pearson_r_absorbance_380_780_nm": float(
                    np.corrcoef(abs_original, abs_dna)[0, 1]
                ),
                "lambda_max_original_nm": float(wl_original[peak_original]),
                "lambda_max_dna_nm": float(wl_dna[peak_dna]),
                "absolute_lambda_max_shift_nm": float(
                    abs(wl_dna[peak_dna] - wl_original[peak_original])
                ),
                "delta_x_dna_minus_original": float(dna["x"] - original["x"]),
                "delta_y_dna_minus_original": float(dna["y"] - original["y"]),
                "delta_xy": float(
                    math.hypot(dna["x"] - original["x"], dna["y"] - original["y"])
                ),
                "delta_E_star_ab": delta_e,
                "delta_L_star": delta_l,
                "delta_C_star_ab": delta_c,
                "delta_H_star_ab": delta_h,
            }
        )
    return coordinates, pairwise, inventory


def write_table(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    key: (f"{value:.12g}" if isinstance(value, float) else value)
                    for key, value in row.items()
                }
            )


def spectral_locus() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    wavelengths = np.arange(int(VISIBLE_LO), int(VISIBLE_HI) + 1)
    xyz = np.asarray([CMFS[wavelength] for wavelength in wavelengths], dtype=float)
    denominator = np.maximum(xyz.sum(axis=1), 1e-12)
    return wavelengths, xyz[:, 0] / denominator, xyz[:, 1] / denominator


def chromaticity_background(nx: int = 700, ny: int = 700) -> np.ndarray:
    _, locus_x, locus_y = spectral_locus()
    grid_x, grid_y = np.meshgrid(np.linspace(0, 0.8, nx), np.linspace(0, 0.9, ny))
    polygon = MplPath(
        np.column_stack([np.r_[locus_x, locus_x[0]], np.r_[locus_y, locus_y[0]]])
    )
    inside = polygon.contains_points(
        np.column_stack([grid_x.ravel(), grid_y.ravel()])
    ).reshape(grid_x.shape)
    safe_y = np.where(grid_y > 1e-6, grid_y, 1e-6)
    xyz = np.dstack(
        [grid_x / safe_y, np.ones_like(grid_x), (1.0 - grid_x - grid_y) / safe_y]
    )
    rgb = colour.XYZ_to_sRGB(xyz, illuminant=D65_XY, apply_cctf_encoding=True)
    rgb = np.clip(rgb / np.maximum(rgb.max(axis=2, keepdims=True), 1e-9), 0.0, 1.0)
    image = np.ones((ny, nx, 4), dtype=float)
    image[..., :3] = rgb
    image[..., 3] = inside.astype(float)
    return image


def save_figure(fig: plt.Figure, stem: Path, png_dpi: int) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["svg.hashsalt"] = "UVVis-to-CIE-D65-2deg-20260812-v01"
    fig.savefig(stem.with_suffix(".png"), dpi=png_dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_uvvis(
    spectra: dict[str, tuple[np.ndarray, np.ndarray]],
    pairwise: list[dict[str, Any]],
    stem: Path,
    png_dpi: int,
) -> None:
    metrics = {row["source_colour_label"]: row for row in pairwise}
    fig, axes = plt.subplots(2, 3, figsize=(10.5, 6.8), sharex=True)
    axes_flat = axes.ravel()
    # Put the non-data information panel in the upper-right cell so that the
    # three lower data panels form a complete row with consistent x-axis labels.
    panel_index = {"black": 0, "purple": 1, "blue": 3, "red": 4, "yellow": 5}
    for colour_name in EXPECTED_COLOURS:
        index = panel_index[colour_name]
        ax = axes_flat[index]
        original_wl, original_abs = visible_spectrum(*spectra[f"{colour_name} original"])
        dna_wl, dna_abs = visible_spectrum(*spectra[f"{colour_name} dna"])
        dark, pale = PAIR_STYLES[colour_name]
        ax.plot(original_wl, original_abs, color=dark, lw=1.8, label="Original")
        ax.plot(dna_wl, dna_abs, color=pale, lw=1.8, ls="--", label="DNA-containing")
        ax.set_title(colour_name.capitalize(), fontsize=11, fontweight="bold")
        ax.set_xlim(VISIBLE_LO, VISIBLE_HI)
        ax.set_ylim(bottom=0)
        ax.grid(True, color="0.85", lw=0.6)
        metric = metrics[colour_name]
        ax.text(
            0.97,
            0.93,
            f"r = {metric['pearson_r_absorbance_380_780_nm']:.6f}\n"
            f"|Δλmax| = {metric['absolute_lambda_max_shift_nm']:.0f} nm",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.9),
        )
        if index >= 3:
            ax.set_xlabel("Wavelength (nm)")
        else:
            ax.tick_params(axis="x", labelbottom=False)

    info_ax = axes_flat[2]
    info_ax.axis("off")
    handles = [
        Line2D([], [], color="0.2", lw=1.8, label="Original ink"),
        Line2D([], [], color="0.55", lw=1.8, ls="--", label="DNA-containing ink"),
    ]
    info_ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=10)
    info_ax.text(
        0.0,
        0.62,
        "Source measurement labels retained:\nblack, purple, blue, red, yellow.\n\n"
        "Analysis range: 380–780 nm\nData interval: 1 nm",
        transform=info_ax.transAxes,
        ha="left",
        va="top",
        fontsize=9.5,
        linespacing=1.4,
    )
    fig.suptitle(
        "UV–visible absorbance spectra of original and DNA-containing inks",
        fontsize=14,
        fontweight="bold",
    )
    fig.supylabel("Absorbance", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, stem, png_dpi)


def plot_cie(
    coordinates: list[dict[str, Any]], stem: Path, png_dpi: int
) -> None:
    by_sample = {row["sample"]: row for row in coordinates}
    fig, ax = plt.subplots(figsize=(8.8, 6.6))
    ax.imshow(
        chromaticity_background(),
        origin="lower",
        extent=(0, 0.8, 0, 0.9),
        interpolation="bilinear",
        zorder=0,
    )
    wavelengths, locus_x, locus_y = spectral_locus()
    ax.plot(
        np.r_[locus_x, locus_x[0]],
        np.r_[locus_y, locus_y[0]],
        color="black",
        lw=1.5,
        zorder=3,
    )
    ax.grid(True, color="0.55", lw=0.45, alpha=0.65, zorder=1)
    ax.set_axisbelow(False)

    centre_x, centre_y = float(locus_x.mean()), float(locus_y.mean())
    placed: list[tuple[float, float]] = []
    for wavelength in (380, 460, 470, 480, 490, 500, 510, 520, 530, 540, 550,
                       560, 570, 580, 590, 600, 620, 650, 700):
        index = int(np.argmin(np.abs(wavelengths - wavelength)))
        point_x, point_y = float(locus_x[index]), float(locus_y[index])
        delta_x, delta_y = point_x - centre_x, point_y - centre_y
        norm = math.hypot(delta_x, delta_y) or 1.0
        label_x = point_x + 0.052 * delta_x / norm
        label_y = point_y + 0.052 * delta_y / norm
        if any(math.hypot(label_x - x, label_y - y) < 0.045 for x, y in placed):
            continue
        placed.append((label_x, label_y))
        ax.plot(point_x, point_y, "k.", ms=3.5, zorder=4)
        ax.annotate(
            str(wavelength),
            (label_x, label_y),
            ha="center",
            va="center",
            fontsize=7.3,
            zorder=5,
            bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.65),
        )

    ax.plot(D65_XY[0], D65_XY[1], "k+", ms=11, mew=1.7, zorder=7)
    ax.annotate(
        "D65", D65_XY, xytext=(7, 7), textcoords="offset points", fontsize=8.5, zorder=7
    )

    handles = [
        Line2D([], [], marker="+", color="black", ls="none", ms=9, mew=1.6,
               label="D65 white point")
    ]
    for colour_name in EXPECTED_COLOURS:
        dark, pale = PAIR_STYLES[colour_name]
        original = by_sample[f"{colour_name} original"]
        dna = by_sample[f"{colour_name} dna"]
        ax.plot(
            [original["x"], dna["x"]],
            [original["y"], dna["y"]],
            color=dark,
            lw=1.15,
            alpha=0.85,
            zorder=6,
        )
        for row, face in ((original, dark), (dna, pale)):
            ax.plot(
                row["x"], row["y"], "o", mfc=face, mec="black", mew=0.9, ms=9,
                zorder=7,
            )
            handles.append(
                Line2D([], [], marker="o", ls="none", mfc=face, mec="black",
                       mew=0.9, ms=8, label=row["display_label"])
            )

    ax.set_xlim(0, 0.8)
    ax.set_ylim(0, 0.9)
    ax.set_aspect("equal")
    ax.set_xlabel("x", fontsize=12, fontweight="bold")
    ax.set_ylabel("y", fontsize=12, fontweight="bold")
    ax.set_title(
        "CIE 1931 chromaticity diagram\n"
        "CIE 1931 2° Standard Observer, illuminant D65",
        fontsize=11.5,
    )
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=8.2,
        framealpha=1.0,
        borderpad=0.6,
        labelspacing=0.4,
        handletextpad=0.7,
    )
    save_figure(fig, stem, png_dpi)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--png-dpi", type=int, default=600)
    args = parser.parse_args()

    input_path = args.input.resolve()
    output_root = args.output_root.resolve()
    figure_dir = output_root / "figures"
    table_dir = output_root / "tables"
    spectra = read_uvvis_export(input_path)
    coordinates, pairwise, inventory = build_tables(spectra)

    coordinate_path = table_dir / "cie_coordinates_D65_2deg.csv"
    pairwise_path = table_dir / "original_vs_DNA_pairwise_metrics.csv"
    inventory_path = table_dir / "uvvis_input_inventory.csv"
    write_table(coordinate_path, coordinates)
    write_table(pairwise_path, pairwise)
    write_table(inventory_path, inventory)

    uvvis_stem = figure_dir / "UVVis_absorbance_original_vs_DNA_v01"
    cie_stem = figure_dir / "CIE1931_chromaticity_D65_2deg_original_vs_DNA_v01"
    plot_uvvis(spectra, pairwise, uvvis_stem, args.png_dpi)
    plot_cie(coordinates, cie_stem, args.png_dpi)

    metadata = {
        "analysis": "UV–vis absorbance to transmittance-derived CIE colorimetry",
        "input": {
            "path": str(input_path),
            "sha256": sha256(input_path),
            "bytes": input_path.stat().st_size,
            "source_labels": list(EXPECTED_SAMPLES),
        },
        "parameters": {
            "source_scan_range_nm": [200, 800],
            "analysis_range_nm": [380, 780],
            "data_interval_nm": 1,
            "absorbance_to_transmittance": "T(lambda) = 10^(-A(lambda))",
            "observer": OBSERVER,
            "illuminant": ILLUMINANT,
            "XYZ_method": METHOD,
            "white_point_xy": D65_XY.tolist(),
            "sample_label_policy": "retain labels in raw UV–vis export",
        },
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "colour-science": colour.__version__,
            "matplotlib": matplotlib.__version__,
            "platform": platform.platform(),
        },
        "outputs": [
            str(path.relative_to(output_root))
            for path in sorted(output_root.rglob("*"))
            if path.is_file() and path.name != "run_metadata.json"
        ],
    }
    metadata_path = output_root / "run_metadata.json"
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n")

    print(f"Input: {input_path}")
    print(f"Input SHA-256: {metadata['input']['sha256']}")
    print(f"Coordinates: {coordinate_path}")
    print(f"Pairwise metrics: {pairwise_path}")
    print(f"Figures: {figure_dir}")
    print(f"Metadata: {metadata_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
