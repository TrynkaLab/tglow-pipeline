#!/usr/bin/env python

"""QC Tab 4 helper: pair up a "before decon" and "after decon" registration-merged
OME-TIFF (both written by stage_cellprofiler.py, once against the raw image dir and
once against the decon dir - see processes/qc.nf: qc_decon_samples) into one
side-by-side max-projected PNG per channel, center-cropped to --crop_pct of the
original size so decon's effect is actually visible at QC-thumbnail scale.

Run once per sampled field by qc_decon_samples. Output filenames
(<plate>_<well>_<field>_ch<channel>_cells<n_cells>_before_after.png) are the exact
naming convention tglow.qc.tab_decon.build_before_after_images expects - field and
cell count are part of the name because samples are picked per field by cell
density (see select_decon_samples.py), so several fields of one plate can appear.

Either input dir may be empty - qc_decon_samples skips staging a side whose image dir
is a dummy (missing/dangling), most often the raw pre-decon images when they weren't
kept for the run. That side is then drawn as a blank panel, and the PNGs are written as
usual, so Tab 4 degrades to "nothing to show here" instead of failing the run.
"""

import argparse
import glob
import logging
import os

import numpy as np
import tifffile
from matplotlib import pyplot as plt

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


# Panel size used for a blank side when neither side has images, so there is nothing to
# take the real field dimensions from. Only affects the aspect ratio of an empty plot.
BLANK_PANEL_SHAPE = (512, 512)


def load_merged_stack(stage_dir):
    """stage_cellprofiler.py --output_format OME_TIFF writes one <field>.ome.tiff per field,
    each a (C, Z, Y, X) stack with every registration-merged channel. qc_decon_samples
    stages the single sampled field (--fields <field>), so just take the first one found.

    Returns None when the dir holds no OME-TIFF: qc_decon_samples leaves that side's output
    dir empty when its image dir was a dummy, and the panel is then rendered blank."""
    paths = sorted(glob.glob(os.path.join(stage_dir, "**", "*.ome.tiff"), recursive=True))
    if not paths:
        log.warning(f"No .ome.tiff files found under {stage_dir} - rendering that panel blank")
        return None

    return tifffile.imread(paths[0])


def max_project_channels(stack):
    """(C, Z, Y, X) -> list of (Y, X) max projections, one per channel."""
    if stack.ndim == 4:
        return [np.max(stack[c], axis=0) for c in range(stack.shape[0])]
    if stack.ndim == 3:
        # Already max-projected upstream (rn_max_project) - (C, Y, X)
        return [stack[c] for c in range(stack.shape[0])]
    raise RuntimeError(f"Unexpected stack shape {stack.shape}, expected (C,Z,Y,X) or (C,Y,X)")


def center_crop(img, pct):
    """Crop the centered pct% of img along each of Y/X - decon effects are often too
    subtle to see when the whole field is squeezed into a small QC thumbnail, so
    zooming into the middle of the field (default 25%, i.e. 1/16th of the area)
    makes them easier to spot."""
    if pct >= 100:
        return img

    h, w = img.shape
    crop_h = max(1, round(h * pct / 100))
    crop_w = max(1, round(w * pct / 100))
    y0 = (h - crop_h) // 2
    x0 = (w - crop_w) // 2
    return img[y0:y0 + crop_h, x0:x0 + crop_w]


def cropped_channels(stack, crop_pct):
    """Max-project and center-crop every channel of stack, or None for a missing side."""
    if stack is None:
        return None

    return [center_crop(img, crop_pct) for img in max_project_channels(stack)]


def panel(channels, channel, other_channels):
    """(image, title suffix) for one side of one channel's figure.

    A missing side is drawn as zeros shaped like the other side's channel, so the two
    panels stay the same size; if neither side has images there is no real shape to
    borrow and BLANK_PANEL_SHAPE is used."""
    if channels is not None:
        return channels[channel], ""

    shape = other_channels[channel].shape if other_channels is not None else BLANK_PANEL_SHAPE
    return np.zeros(shape, dtype=np.uint16), " (no images)"


def main(args):
    before_channels = cropped_channels(load_merged_stack(args.before), args.crop_pct)
    after_channels = cropped_channels(load_merged_stack(args.after), args.crop_pct)

    if before_channels is None and after_channels is None:
        # Nothing to take a channel count from either - one blank pair still gives Tab 4 a
        # tile (and qc_decon_samples an output file to satisfy its `path "before_after/*.png"`)
        log.warning("Neither side has images - writing a single blank before/after pair")
        n_channels = 1
    elif before_channels is None:
        n_channels = len(after_channels)
    elif after_channels is None:
        n_channels = len(before_channels)
    else:
        n_channels = min(len(before_channels), len(after_channels))
        if len(before_channels) != len(after_channels):
            log.warning(f"Before ({len(before_channels)}) and after ({len(after_channels)}) channel counts differ - showing the common {n_channels}")

    os.makedirs(args.output, exist_ok=True)

    for channel in range(n_channels):
        before_img, before_suffix = panel(before_channels, channel, after_channels)
        after_img, after_suffix = panel(after_channels, channel, before_channels)

        fig, axes = plt.subplots(1, 2, figsize=(8, 4))
        for ax, img, title in zip(axes,
                                  [before_img, after_img],
                                  [f"Before decon{before_suffix}", f"After decon{after_suffix}"]):
            vmax = (img.max() if args.normalize_to_max else np.percentile(img, 99.5)) or 1
            ax.imshow(img, cmap="gray", vmin=0, vmax=vmax)
            ax.set_title(title)
            ax.axis("off")

        fig.suptitle(f"{args.plate} {args.well} field {args.field} - channel {channel} ({args.n_cells} cells)")
        outfile = os.path.join(args.output, f"{args.plate}_{args.well}_{args.field}_ch{channel}_cells{args.n_cells}_before_after.png")
        # 300 dpi (matching run_flatfield_estimation.py's own plots) so the published
        # PNG is usable outside the report - e.g. dropped into a figure or zoomed into
        # for a real look at the decon result. The QC report embeds a copy downscaled
        # to assets.MAX_IMAGE_DIMENSION regardless, so this doesn't grow the report.
        fig.savefig(outfile, dpi=300, bbox_inches="tight")
        plt.close(fig)
        log.info(f"Wrote {outfile}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build side-by-side before/after decon QC images for one sampled well.")
    parser.add_argument("--before", required=True, help="Dir of registration-merged OME-TIFFs staged from the raw (pre-decon) images. May be empty - the before panel is then blank")
    parser.add_argument("--after", required=True, help="Dir of registration-merged OME-TIFFs staged from the decon output. May be empty - the after panel is then blank")
    parser.add_argument("--plate", required=True, help="Reference plate name (used in output filenames)")
    parser.add_argument("--well", required=True, help="Well ID, e.g. A01 (used in output filenames)")
    parser.add_argument("--field", required=True, help="Field number the before/after stacks were staged from (used in output filenames)")
    parser.add_argument("--n_cells", required=True, type=int, help="Segmented cell count of that field - why it was sampled (used in output filenames and titles)")
    parser.add_argument("--output", required=True, help="Output directory for the before/after PNGs")
    parser.add_argument("--crop_pct", type=float, default=25.0, help="Center crop applied to each channel before plotting, as a %% of the original width/height (100 = no crop). Default: 25.")
    parser.add_argument("--normalize-to-max", action=argparse.BooleanOptionalAction, default=False,
                         help="Scale each panel's displayed intensity range to its own actual max pixel value, instead of "
                              "the default 99.5th-percentile clip (which is more robust to a single hot-pixel outlier "
                              "dominating the contrast). Default: false.")
    args = parser.parse_args()
    main(args)
