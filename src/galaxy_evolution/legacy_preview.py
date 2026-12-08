from math import ceil
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np
from PIL import Image

from .io import atomic, rows


def make_preview(root: Path, manifest: Path, output: Path, snapshot: int = 91) -> Path:
    """Save a contact sheet of up to 20 families using their rendered RGB JPEGs."""
    rendered = (row for row in rows(manifest)
                if row["snapshot"] == snapshot and row["status"] == "rendered")
    families = {}
    for row in sorted(rendered, key=lambda item: (item["descendant_subfind"], item["trajectory_id"],
                                                  item["view"] != "v3", item["view"], item["jpeg_path"])):
        families.setdefault(row["trajectory_id"], row)
    selected = list(families.values())[:20]
    if not selected:
        raise ValueError(f"No rendered images at snapshot {snapshot}")

    columns = min(5, len(selected))
    height = ceil(len(selected) / columns)
    background, ink, quiet = "#f7f8fb", "#15283a", "#53657a"
    figure = Figure(figsize=(max(4.4, columns * 2.55), height * 2.8 + 0.95), facecolor=background)
    FigureCanvasAgg(figure)
    axes = figure.subplots(height, columns, squeeze=False)
    figure.subplots_adjust(left=.045, right=.955, bottom=.065, top=.86 if height == 1 else .90,
                           wspace=.10, hspace=.30)
    figure.suptitle(f"Legacy-like galaxy cutouts at snapshot {snapshot}", x=.045, y=.98,
                    ha="left", color=ink, fontsize=17 if columns > 2 else 11, fontweight="bold")
    figure.text(.045, .94 if height == 1 else .948,
                f"{len(selected)} of {len(families)} rendered families · TNG HSC g/r/z with DR8 observing effects",
                color=quiet, fontsize=9 if columns > 2 else 6)

    for axis in axes.flat:
        axis.set_axis_off()
    for axis, row in zip(axes.flat, selected):
        with Image.open(root / row["jpeg_path"]) as image:
            if image.mode != "RGB" or image.format != "JPEG":
                raise ValueError(f"Expected an RGB JPEG at {row['jpeg_path']}")
            axis.imshow(np.asarray(image), interpolation="nearest")
        axis.set_title(f"Subfind {row['descendant_subfind']}  ·  {row['view']}", loc="left",
                       color=ink, fontsize=9, pad=4)
    figure.text(.045, .022, "Labels identify descendants. Each tile preserves the saved JPEG's orientation and colors.",
                color=quiet, fontsize=8 if columns > 2 else 5.5)
    atomic(output, lambda temp: figure.savefig(temp, format="png", dpi=160))
    return output
