#!/usr/bin/env python

"""QC Tab 7 helper: render one debris-mask overlay PNG for a single sampled
(plate, well, field, channel) - the channel image (from finalize's published
rr__processed_images/{unscaled,scaled} output) with the recomputed debris mask
outlined in red.

Run once per sample selected by select_debris_samples.py, via the
qc_debris_samples Nextflow process (see processes/qc.nf), which first stages the
field's image + cell mask together into <path>/<plate>/<row>/<col>/ - the same
combined-directory layout processes/intensity.nf builds for measure_intensity
(input/${well.relpath}/) - so this reads them with the exact same AICSImageReader/
ImageQuery machinery measure_well itself uses (read_stack returns a proper CZYX
array via OME-aware axis resolution), rather than a raw tifffile.imread that has
no way to know which axis is actually the channel axis.

3D input (Z > 1) is supported: the debris mask is computed over the full
volume, same as measure_intensity, and displayed as a max-intensity projection
with the debris mask outlined wherever it occurs in any plane. The outline
therefore covers more area than the voxel-based debris_percentage reflects.

Output filename (<plate>_<well>_<field>_ch<channel>_<sample_class>_pct<debris_percentage>_ratio<threshold_ratio>_debris.png)
is the exact naming convention tglow.qc.tab_debris.sample_debris_images expects -
same "encode identifying metadata in the filename" convention
make_decon_before_after.py/tab_decon.BEFORE_AFTER_RE already use.

Debris mask is recomputed with calculate_debris_mask (imported directly from
measure_intensity_features_with_debris.py) using the same debris_method/
cellmask_expansion measure_intensity used (both passed in from the
sc_debris_method/sc_cellmask_expansion pipeline params; value_norm stays at its
fixed default of 256), so the overlay matches what was actually measured.
"""

import argparse
import logging
import os

import numpy as np
from matplotlib import pyplot as plt

from tglow.io.image_query import ImageQuery
from tglow.io.tglow_io import AICSImageReader

from measure_intensity_features_with_debris import calculate_debris_mask

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


def main(args):
    image_reader = AICSImageReader(args.path, pattern="*.ome.tiff")
    cell_reader = AICSImageReader(args.path, pattern="*cell_mask*.tiff")

    image_query = ImageQuery.from_plate_well(args.plate, args.well)
    image_query.field = str(args.field)

    image = image_reader.read_stack(image_query)
    cell_mask = cell_reader.read_stack(image_query)

    _, masks = calculate_debris_mask(
        image=image,
        cell_mask=cell_mask,
        channel=args.channel,
        cellmask_expansion=args.cellmask_expansion,
        method=args.debris_method,
        value_norm=args.value_norm,
        return_masks=True,
    )

    display_img = masks["image"]
    debris_mask = masks["debris_mask"]

    # 3D input: the debris mask is computed over voxels, but imshow/contour
    # need 2D - show the MIP with the debris mask projected over Z (any plane)
    is_3d = display_img.ndim == 3
    if is_3d:
        display_img = display_img.max(axis=0)
        debris_mask = debris_mask.any(axis=0)

    os.makedirs(args.output, exist_ok=True)

    finite = display_img[np.isfinite(display_img)]
    if args.normalize_to_max:
        vmax = finite.max() if finite.size else 1
    else:
        vmax = np.percentile(finite, 99.5) if finite.size else 1
    vmax = vmax or 1

    fig, (ax_without, ax_with) = plt.subplots(1, 2, figsize=(12, 6))
    for ax in (ax_without, ax_with):
        im = ax.imshow(display_img, cmap="gray", vmin=0, vmax=vmax)
        ax.axis("off")
    mip_label = " (MIP)" if is_3d else ""
    ax_without.set_title(f"Without debris mask{mip_label}")
    ax_with.set_title(f"With debris mask{mip_label}")
    if debris_mask.any():
        ax_with.contour(debris_mask, colors="red", linewidths=0.8)
    fig.colorbar(im, ax=[ax_without, ax_with], shrink=0.8, label="Intensity")
    # Rounded once, for both the title and the filename: the QC report's image
    # caption is parsed back out of the filename (see tab_debris.sample_debris_images),
    # so a single format here keeps the caption and the plot showing the same numbers.
    pct_str = f"{float(args.debris_percentage):.2f}"
    ratio_str = f"{float(args.threshold_ratio):.2f}"

    # Class tokens are snake_case in the filename ("no_debris"); read better spaced out
    class_label = args.sample_class.replace("_", " ")
    fig.suptitle(f"{args.plate} {args.well} field {args.field} - channel {args.channel} ({class_label})\ndebris%={pct_str}, ratio={ratio_str}")

    outfile = os.path.join(
        args.output,
        f"{args.plate}_{args.well}_{args.field}_ch{args.channel}_{args.sample_class}_pct{pct_str}_ratio{ratio_str}_debris.png",
    )
    # 300 dpi (matching run_flatfield_estimation.py's own plots) so the published PNG is
    # usable outside the report - the debris contour is thin enough that 150 dpi loses it
    # when you zoom in. The QC report embeds a copy downscaled to
    # assets.MAX_IMAGE_DIMENSION regardless, so this doesn't grow the report.
    fig.savefig(outfile, dpi=300, bbox_inches="tight")
    plt.close(fig)
    log.info(f"Wrote {outfile}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Render a debris-mask overlay PNG for one sampled image.")
    parser.add_argument("--path", required=True, help="Directory staged as <plate>/<row>/<col>/ holding the field's merged OME-TIFF and matching cell mask TIFF (same layout measure_intensity's own --path expects)")
    parser.add_argument("--channel", type=int, required=True, help="0-indexed channel to evaluate (matches the ch<N>__ column convention)")
    parser.add_argument("--plate", required=True)
    parser.add_argument("--well", required=True)
    parser.add_argument("--field", required=True)
    parser.add_argument("--sample_class", required=True, help="Debris classification this sample belongs to ('no_debris', 'unusually_high_debris' or 'debris'), embedded verbatim in the output filename and shown space-separated in the plot title")
    parser.add_argument("--debris_percentage", required=True, help="Measured debris percentage, embedded in the output filename/title")
    parser.add_argument("--threshold_ratio", required=True, help="Measured threshold/mean ratio, embedded in the output filename/title")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument("--cellmask-expansion", type=int, default=0, help="Cell mask expansion in pixels - must match the value measure_intensity used. Default: 0.")
    parser.add_argument("--debris-method", default="Otsu_log", help="Debris thresholding method - must match the method measure_intensity used. Default: Otsu_log.")
    parser.add_argument("--value-norm", type=int, default=256, help="Value normalisation for Otsu_log. Default: 256.")
    parser.add_argument("--normalize-to-max", action=argparse.BooleanOptionalAction, default=False,
                         help="Scale the displayed intensity range to this image's own max pixel value, instead of "
                              "the default 99.5th-percentile clip (which is more robust to a single hot-pixel outlier "
                              "dominating the contrast). Default: false.")
    args = parser.parse_args()
    main(args)
