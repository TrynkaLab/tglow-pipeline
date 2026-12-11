#!/usr/bin/env python 

from math import sqrt
from skimage import data, transform, io, exposure
from skimage.feature import blob_log
from skimage.color import rgb2gray
from skimage.filters import threshold_otsu, threshold_multiotsu
from skimage.registration import phase_cross_correlation
from scipy.spatial.distance import cdist
from scipy import ndimage
from tglow.io.tglow_io import AICSImageReader

import matplotlib.pyplot as plt
from scipy.ndimage import shift
from tifffile import imread, imwrite
from tglow.utils.tglow_plot import plot_grey_as_magma, plot_registration_imgs, composite_images, plot_blobs, plot_histogram
from tglow.utils.tglow_utils import float_to_16bit_unint
import numpy as np
import os

import copy
import logging
import argparse

# Logging
logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

#--------------------------------------------------------------
def filter_close_points(points, distance_threshold):
    # Calculate pairwise distances
    distances = cdist(points[:,0:2],points[:,0:2])
    
    # Create a mask for points that are close to each other
    # We use the upper triangle of the distance matrix to avoid self-comparisons
    #mask = np.triu(distances < distance_threshold, k=1)
    mask = distances < distance_threshold
    np.fill_diagonal(mask, False)
    
    # Find indices of points to keep (not close to any other point)
    indices_to_keep = ~np.any(mask, axis=1)
    
    # Apply the mask to filter the original array
    filtered_points = points[indices_to_keep]
    
    return filtered_points

#--------------------------------------------------------------
def find_extreme_values(data, percent=5):
    lower_percentile = np.percentile(data, percent)
    upper_percentile = np.percentile(data, 100 - percent)
    return [lower_percentile <= x <= upper_percentile for x in data]

#--------------------------------------------------------------
def filter_by_sd(data, sd_threshold=2):
    """
    Filter values within a specified standard deviation threshold and return their indexes.
    
    Parameters:
    - data: array-like, the input data
    - sd_threshold: float, the number of standard deviations to use as the threshold (default: 2)
    
    Returns:
    - numpy array of indexes where values are within the SD threshold
    """
    
    # Convert input to numpy array if it's not already
    data = np.array(data)
    
    # Calculate mean and standard deviation
    mean = np.mean(data)
    std = np.std(data)
    
    # Calculate lower and upper bounds
    lower_bound = mean - sd_threshold * std
    upper_bound = mean + sd_threshold * std
    
    # Find indexes where values are within the bounds
    indexes = np.where((data >= lower_bound) & (data <= upper_bound))[0]
    
    return indexes

#--------------------------------------------------------------
def bead_snr(crop, background_mask, sigma=1):
    """Signal to noise ratio of a raw (not normalised) ZYX bead crop.

    Background and noise come from the outer border of the crop (background_mask, YX, applied
    to every z plane): the median, and the robust SD as 1.4826 * MAD. The signal is the maximum
    of a Gaussian smoothed copy (sigma in voxels) minus that background, so a single hot pixel
    can't set the peak.
    """
    crop = np.asarray(crop, dtype=np.float64)
    bg = crop[:, background_mask]
    bg_median = np.median(bg)
    noise = 1.4826 * np.median(np.abs(bg - bg_median))
    if noise <= 0:
        # MAD is 0 when most border voxels share one value (e.g. clipped at the camera offset)
        noise = np.std(bg)
    peak = np.max(ndimage.gaussian_filter(crop, sigma))
    if noise <= 0:
        return np.inf if peak > bg_median else 0.0
    return (peak - bg_median) / noise

#--------------------------------------------------------------
def fetch_blobcrops(raw_img, img_prefix, border_window, xy_window, bead_dist):
    """Crop the beads (that pass the neighbour and position filters) of one field.

    Returns the max normalised crops; per crop, a dict with the field, blob position and SNR
    (measured on the raw crop, before normalisation); and the field's normalised max projection."""

    # Remove blobs that have a in this window
    bead_window = round(bead_dist)
    
    # Define the window to consider blobs
    border_limits = {"ymin": border_window,
                    "ymax": raw_img.shape[1]-border_window,
                    "xmin": border_window,
                    "xmax": raw_img.shape[2]-border_window}

    # Max project
    raw_img_max = np.max(raw_img, axis=0)

    # Plot 
    #plot_grey_as_magma(raw_img_max, f"{outdir}/fields/{img_prefix}_raw_img_max.png")

    norm_img_max = raw_img_max / np.max(raw_img_max)

    # Plot 
    #plot_grey_as_magma(norm_img_max, f"{outdir}/fields/{img_prefix}_norm_img_max.png")

    # Identify blobs in 2d
    blobs_log = blob_log(norm_img_max,
                        min_sigma=1,
                        max_sigma=5,
                        num_sigma=10,
                        threshold=0.01,
                        exclude_border=True)

    # Calculate the radii of the blobs
    #blobs_log[:, 2] = blobs_log[:, 2] * sqrt(2)
    plot_blobs(norm_img_max, f"{outdir}/fields/{img_prefix}_blobs_raw.png", blobs_log)
    np.savetxt(f'{outdir}/fields/{img_prefix}_blobs_raw.tsv', blobs_log, delimiter='\t')

    log.info(f"Detected {blobs_log.shape[0]} beads")

    # Filter blobs closer together then the window
    blobs_filtered = filter_close_points(blobs_log, bead_window)

    # Filter XY
    keeps = (blobs_filtered[:,0] >= border_limits["ymin"]) & (blobs_filtered[:,0] <= border_limits["ymax"])
    keeps = keeps & (blobs_filtered[:, 1] >= border_limits["xmin"]) & (blobs_filtered[:,1] <= border_limits["xmax"])

    blobs_filtered = blobs_filtered[keeps,:]

    log.info(f"Kept {blobs_filtered.shape[0]} beads after filtering for neighbours & position. {round((blobs_filtered.shape[0] / blobs_log.shape[0])*100, 2)}%")

    bead_crops = []
    bead_info = []
    for blob in blobs_filtered:
        y, x, r = blob
        
        # Y, if window is even add 1 so there is a center pixel
        ymin = round( y - xy_window)
        if (xy_window*2) % 2 == 0:
            ymax = round( y + xy_window) + 1
        else:
            ymax = round( y + xy_window)

        # X, if window is even add 1 so there is a center pixel
        xmin = round( x - xy_window)
        if (xy_window*2) % 2 == 0:
            xmax = round( x + xy_window) + 1
        else:
            xmax = round( x + xy_window)

        cur_crop=raw_img[:,ymin:ymax, xmin:xmax].astype(np.float64)
        snr = bead_snr(cur_crop, border_mask(cur_crop.shape[1:]))
        cur_crop=cur_crop/np.max(cur_crop)
        bead_crops.append(cur_crop)
        bead_info.append({"field": img_prefix, "y": y, "x": x, "sigma": r, "snr": snr})

    # The normalised max projection is returned for the blob plot of the final beads, which main
    # writes once all the filters have run
    return bead_crops, bead_info, norm_img_max.astype(np.float32)

def psf_center_of_mass(psf_norm, background_mask):
    """Centre of mass (z, y, x) of the PSF's core, in a PSF normalised to a max of 1.

    The core is the connected region around the peak that is at least half the maximum, after
    subtracting the median background of the outer border. Taking the centre of mass of the
    whole stack, or after an Otsu threshold, can miss the bead: the background fills most of
    the box, and when it is high (relative to the peak) Otsu can fall below it, so the
    "centre of mass" is the middle of the box and the PSF is not moved at all.
    """
    background = np.median(psf_norm[:, background_mask])
    core = np.clip(psf_norm - background, 0, None)
    core = core / np.max(core)

    # Keep only the half max region connected to the peak, so a stray bright spot in the
    # crop can't pull the centre
    labels, _ = ndimage.label(core >= 0.5)
    peak = np.unravel_index(np.argmax(core), core.shape)
    core[labels != labels[peak]] = 0

    return np.array(ndimage.center_of_mass(core))


def finalize_psf(psf, background_mask):
    """Centre, trim and normalise a mean bead PSF (ZYX).

    Returns the centred PSF and the centred, background removed PSF, both uint16.
    """
    # set values < 0 to 0
    psf_final = copy.deepcopy(psf).astype(np.float64)
    psf_final[psf_final < 0] = 0
    psf_final = psf_final / np.max(psf_final)

    # Align the core of the PSF to the middle voxel. (n - 1) / 2 is the middle voxel, so that
    # after trimming 2 voxels off every side, it is still in the middle
    center = (np.array(psf_final.shape) - 1) / 2
    center_of_mass = psf_center_of_mass(psf_final, background_mask)
    log.info(f"Centre of mass of the PSF core (zyx): {np.round(center_of_mass, 2)}, shifting by {np.round(center - center_of_mass, 2)}")

    psf_final = ndimage.shift(psf_final, center-center_of_mass)

    # Re normalize post shift
    psf_final = psf_final / np.max(psf_final)

    # Find the background region
    psf_final_background = np.max(psf_final[:, background_mask])

    # Trim arround the edges to black borders that could be introduced during registration
    psf_final = psf_final[2:(psf_final.shape[0]-2),2:(psf_final.shape[1]-2),2:(psf_final.shape[2]-2)]

    psf_final_thresh = copy.deepcopy(psf_final)
    #thresh = threshold_multiotsu(psf_final, classes=2)[0]
    #psf_final_thresh[psf_final_thresh < thresh] = 0
    psf_final_thresh = psf_final_thresh - psf_final_background

    # Covert to uint16
    psf_final = psf_final / np.max(psf_final)
    psf_final = float_to_16bit_unint(psf_final * np.iinfo(np.uint16).max)

    psf_final_thresh = psf_final_thresh / np.max(psf_final_thresh)
    psf_final_thresh = float_to_16bit_unint(psf_final_thresh * np.iinfo(np.uint16).max)

    return psf_final, psf_final_thresh


def border_mask(shape_yx, fraction=0.1):
    """Boolean YX mask of the outer border (fraction of each side), for every z plane with img[:, mask]."""
    border_y = max(1, round(shape_yx[0]*fraction))
    border_x = max(1, round(shape_yx[1]*fraction))
    mask = np.zeros(shape_yx, dtype=bool)
    mask[:border_y, :] = True
    mask[-border_y:, :] = True
    mask[:, :border_x] = True
    mask[:, -border_x:] = True
    return mask


def write_bead_table(path, bead_info, snr_keep, status):
    """One row per bead that passed the neighbour / position filters, with its SNR and where it
    ended up: low_snr, intensity_outlier, registration_reference (the bead the others are
    registered to; not in the mean itself), no_signal_after_background, registration_outlier
    or in_psf. Status is empty for beads not yet assigned (a run that stopped early)."""
    with open(path, "w") as fh:
        fh.write("field\ty\tx\tsigma\tsnr\tkept_snr\tstatus\tin_psf\n")
        for b, k, s in zip(bead_info, snr_keep, status):
            fh.write(f"{b['field']}\t{b['y']:.1f}\t{b['x']:.1f}\t{b['sigma']:.3f}\t{b['snr']:.2f}\t"
                     f"{int(k)}\t{s}\t{int(s == 'in_psf')}\n")


#--------------------------------------------------------------
def fwhm(profile, spacing):
    """FWHM of a 1d profile (in the units of spacing), by linear interpolation either side of the peak."""
    p = profile - profile.min()
    peak = int(np.argmax(p))
    half = p[peak] / 2
    if half <= 0:
        return np.nan
    left = peak
    while left > 0 and p[left] > half:
        left -= 1
    right = peak
    while right < len(p) - 1 and p[right] > half:
        right += 1
    if p[left] > half or p[right] > half:
        return np.nan  # never drops below half max inside the stack
    xl = left + (half - p[left]) / (p[left + 1] - p[left])
    xr = right - 1 + (p[right - 1] - half) / (p[right - 1] - p[right])
    return (xr - xl) * spacing


def plot_psf_slices(psf, pixel_sizes, path, title="", zoom_z=4):
    """XY, XZ and YZ planes through the peak of a ZYX PSF, drawn to scale, plus the lateral and
    axial line profiles with their FWHM. pixel_sizes is (z, y, x) in um; zoom_z limits the z
    axis to +/- that many um around the peak (0 or None for all planes)."""
    psf = np.asarray(psf, dtype=np.float64)
    psf = psf / psf.max()
    dz, dy, dx = pixel_sizes
    nz, ny, nx = psf.shape
    cz, cy, cx = np.unravel_index(np.argmax(psf), psf.shape)

    # Extents in um, centred on the peak
    ext_x = ((-cx - 0.5) * dx, (nx - cx - 0.5) * dx)
    ext_y = ((-cy - 0.5) * dy, (ny - cy - 0.5) * dy)
    ext_z = ((-cz - 0.5) * dz, (nz - cz - 0.5) * dz)

    fig, axes = plt.subplots(1, 5, figsize=(22, 4.5), gridspec_kw={"width_ratios": [1, 1, 1, 1.1, 1.1]})
    kw = dict(cmap="magma", vmin=0, vmax=1, origin="lower", interpolation="nearest")

    im = axes[0].imshow(psf[cz], extent=(*ext_x, *ext_y), **kw)
    axes[0].set(title=f"{title}  XY (z={cz})", xlabel="x (um)", ylabel="y (um)")
    axes[1].imshow(psf[:, cy, :], extent=(*ext_x, *ext_z), **kw)
    axes[1].set(title=f"XZ (y={cy})", xlabel="x (um)", ylabel="z (um)")
    axes[2].imshow(psf[:, :, cx], extent=(*ext_y, *ext_z), **kw)
    axes[2].set(title=f"YZ (x={cx})", xlabel="y (um)", ylabel="z (um)")
    for ax in axes[:3]:
        ax.set_aspect("equal")
    if zoom_z:
        for ax in axes[1:3]:
            ax.set_ylim(-zoom_z, zoom_z)
    fig.colorbar(im, ax=axes[2], fraction=0.046, pad=0.04)

    # Line profiles through the peak
    px, py, pz = psf[cz, cy, :], psf[cz, :, cx], psf[:, cy, cx]
    fx, fy, fz = fwhm(px, dx), fwhm(py, dy), fwhm(pz, dz)
    axes[3].plot((np.arange(nx) - cx) * dx, px, ".-", label=f"x  FWHM {fx:.3f} um")
    axes[3].plot((np.arange(ny) - cy) * dy, py, ".-", label=f"y  FWHM {fy:.3f} um")
    axes[3].set(title="Lateral profile", xlabel="um", ylabel="normalised intensity")
    axes[4].plot((np.arange(nz) - cz) * dz, pz, ".-", color="C2", label=f"z  FWHM {fz:.3f} um")
    axes[4].set(title="Axial profile", xlabel="um", ylabel="normalised intensity")
    if zoom_z:
        axes[4].set_xlim(-zoom_z, zoom_z)
    for ax in axes[3:]:
        ax.legend(fontsize=9)
        ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    log.info(f"PSF peak at zyx ({cz}, {cy}, {cx}); FWHM x {fx:.3f}, y {fy:.3f}, z {fz:.3f} um")


#--------------------------------------------------------------
if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description="Create a PSF from a series of images")
    parser.add_argument('-i','--input', help='Base dir to input organized <plate>/<row>/<col>/<field>.ome.tiff')
    parser.add_argument('-p','--plate', help='Plate to process. Defaults to all detected plates.', nargs='+', default=None)
    parser.add_argument('-w','--well', help='Wells to process (at least one). A01 [A02 B03 ...]', nargs='+', required=True)
    parser.add_argument('--fields', help='Fields to use. <field #1> | [<field #1> <field #2> <field #n>]', nargs='+', default=None)
    parser.add_argument('-c','--channel', help="Channel to distill psf from", required=True)
    parser.add_argument('-o','--output', help='Output folder')
    parser.add_argument('--suffix', help='Suffix to add to the output', default="")
    parser.add_argument('--window', help="xy distance to generate the PSF arround", default=16)
    parser.add_argument('--exclude', help="xy distance arround the edge of the field to exclude blobs", default=20)
    parser.add_argument('--max_distance', help="The distance to consider blobs to close together to use", default=20)
    parser.add_argument('--min_snr', type=float, default=0,
                        help="Drop beads with a lower SNR (peak above the border median, over the border's robust SD; "
                             "see bead_snr.tsv / bead_snr.png). Default 0: keep all, only report the SNRs")
    args = parser.parse_args()

    #args.input = "/lustre/scratch125/humgen/projects/cell_activation_tc/projects/CRISPR_1/pipeline/results/images"
    #args.output = "/lustre/scratch125/humgen/projects/cell_activation_tc/projects/PSF_2/pipeline/results/testing"
    #args.plate = None
    #args.fields = None

    outdir = f"{args.output}"
    suffix = args.suffix
    xy_window = int(args.window)
    border_window = int(args.exclude)
    args.max_distance = int(args.max_distance)
    
    if not os.path.exists(f"{outdir}/fields"):
        os.makedirs(f"{outdir}/fields")

    if args.window >= args.exclude:
        raise RuntimeError("--window is larger then --exclude, this is not allowed as it means the crop will be over the edge of the image")

    #------------------------------------------------------------------
    # Read the bead images
    reader = AICSImageReader(args.input,
                              plates_filter=args.plate,
                              fields_filter=args.fields)
    
    # Get the indexed image queries
    avail_iqs = [x for xs in reader.images.values() for x in xs]    
    
    # Array to save the individual blobcrops, and per crop its field, position and SNR
    bead_crops = []
    bead_info = []
    # Per field (well_f<field>), its normalised max projection, for the blob plots of the final beads
    field_max = {}
    # Voxel size (z, y, x) in um, from the first image read, for the PSF slice plot
    pixel_sizes = None
    # Loop overal all images, and select the matching wells, read them, and fetch bead crops
    for iq in avail_iqs:
        for well in args.well:
            if (iq.get_well_id() == well):
                iq.channel = args.channel
                raw_img = reader.read_image(iq)
                if pixel_sizes is None:
                    pixel_sizes = tuple(reader.get_img(iq).physical_pixel_sizes)
                # Prefix the blob tables with the well, so wells sharing a field number dont overwrite each other

                prefix = f"{well}_f{iq.field}"
                crops, info, field_max[prefix] = fetch_blobcrops(raw_img, prefix, border_window, xy_window, args.max_distance)
                bead_crops.extend(crops)
                bead_info.extend(info)

    nblobs_raw = len(bead_crops)
    if nblobs_raw == 0:
        raise RuntimeError("No beads found in the selected wells / fields")

    #------------------------------------------------------------------
    # Filter on signal to noise, before anything else uses the crops
    snrs = np.array([b["snr"] for b in bead_info])
    snr_keep = snrs >= args.min_snr

    # Track every bead through the filters by its index in bead_info: idx holds the indexes of
    # the beads still in bead_crops, status records where each dropped bead was dropped
    status = np.full(nblobs_raw, "", dtype=object)
    status[~snr_keep] = "low_snr"
    idx = np.flatnonzero(snr_keep)

    # Written now so a run that stops below still has the SNRs; rewritten with the final status
    write_bead_table(f"{outdir}/bead_snr.tsv", bead_info, snr_keep, status)
    plot_histogram(snrs[np.isfinite(snrs)], f"{outdir}/bead_snr.png",
                   title=f"Bead SNR (min_snr {args.min_snr})", xlabel="SNR")

    q = np.percentile(snrs[np.isfinite(snrs)], [5, 25, 50, 75, 95])
    log.info(f"Bead SNR percentiles 5/25/50/75/95: {np.round(q, 1)}")

    bead_crops = [c for c, k in zip(bead_crops, snr_keep) if k]
    log.info(f"Kept {len(bead_crops)} beads with SNR >= {args.min_snr}. {round((len(bead_crops) / nblobs_raw)*100, 2)}%")
    if len(bead_crops) < 2:
        raise RuntimeError(f"Fewer than 2 beads have SNR >= {args.min_snr}; lower --min_snr (see {outdir}/bead_snr.tsv)")

    #------------------------------------------------------------------
    # Calculate the intensity of the beads to identify outliers
    bead_intensity = []
    bead_intensity_mean = []

    for cur_crop in bead_crops:
        bead_intensity.append(np.sum(cur_crop))
        
        # Calculate the mean intensity in the thresholded region
        thresh = threshold_otsu(cur_crop)
        tmp = copy.deepcopy(cur_crop)
        tmp[tmp < thresh] = 0
        
        bead_intensity_mean.append(np.sum(tmp) / np.sum(tmp > 0))

    # Plot histogram of bead intensities
    plot_histogram(bead_intensity, f"{outdir}/bead_integrated_intensity_whole_stack.png")
    plot_histogram(bead_intensity_mean, f"{outdir}/bead_mean_intensity_thresholded_region.png")

    beads_to_keep = np.array(filter_by_sd(bead_intensity_mean, 1.644854))

    # Filter beads which are SD outliers
    bead_intensity_mean = [bead_intensity_mean[i] for i in beads_to_keep]
    bead_intensity = [bead_intensity[i] for i in beads_to_keep]
    bead_crops = [bead_crops[i] for i in beads_to_keep]
    status[np.setdiff1d(idx, idx[beads_to_keep])] = "intensity_outlier"
    idx = idx[beads_to_keep]
    log.info(f"Kept {len(bead_intensity_mean)} beads after filtering for intensity. {round((len(bead_intensity_mean) / nblobs_raw)*100, 2)}%")

    #------------------------------------------------------------------
    # Registration
    beads_final = []
    ref = bead_crops[0]

    # Calculate the mean background signal using the outer 10% voxels in x and y
    # Boolean YX mask of the outer 10% border, applied to every z plane with img[:, background_mask].
    # (Indexing with two index lists, img[:, rows, cols], pairs them up and only samples a few
    # pixels near the corner diagonals, not the border.)
    background_mask = border_mask(ref.shape[1:])

    backgrounds=[]
    for img in bead_crops:
        backgrounds.append(np.percentile(img[:, background_mask], 90))
    background = np.mean(backgrounds)

    errors=[]
    n_empty = 0
    # The reference is only registered against, it isn't added to the mean itself
    status[idx[0]] = "registration_reference"
    reg_idx = []
    for i, img in zip(idx[1:], bead_crops[1:len(bead_crops)]):
        reg_res = phase_cross_correlation(ref, img, upsample_factor=5)
        img_reg = shift(img, shift=reg_res[0])
        img_reg = img_reg - background
        img_reg[img_reg < 0] = 0
        # A crop with no signal above the background is all zero after the subtraction;
        # normalising it would give 0/0 = NaN and make the mean PSF NaN, so drop it
        img_max = np.max(img_reg)
        if not np.isfinite(img_max) or img_max <= 0:
            n_empty += 1
            status[i] = "no_signal_after_background"
            continue
        img_reg = img_reg / img_max
        beads_final.append(img_reg)
        errors.append(reg_res[1])
        reg_idx.append(i)

    if n_empty > 0:
        log.info(f"Dropped {n_empty} beads with no signal above the background ({round(background, 4)}) after registration")

    # Filter outliers based on RMS error
    beads_to_keep = np.array(filter_by_sd(errors, 1.644854))
    beads_final = [beads_final[i] for i in beads_to_keep]
    reg_idx = np.array(reg_idx, dtype=int)
    status[np.setdiff1d(reg_idx, reg_idx[beads_to_keep])] = "registration_outlier"
    status[reg_idx[beads_to_keep]] = "in_psf"

    log.info(f"Kept {len(beads_final)} beads after filtering for registration error outliers. {round((len(beads_final) / nblobs_raw)*100, 2)}%")
    plot_histogram(errors, f"{outdir}/registration_rms_error.png")

    #------------------------------------------------------------------
    # Final status of every bead, and per field the blobs that went into the PSF. run_measure_fwhm.py
    # reads <well>_f<field>_blobs_pos_filtered.tsv, so it measures exactly the beads in the PSF.
    # Every field gets a table, empty if none of its beads made it
    write_bead_table(f"{outdir}/bead_snr.tsv", bead_info, snr_keep, status)
    in_psf = status == "in_psf"
    for prefix, norm_max in field_max.items():
        blobs_psf = np.array([[b["y"], b["x"], b["sigma"]] for b, k in zip(bead_info, in_psf)
                              if k and b["field"] == prefix]).reshape(-1, 3)
        plot_blobs(norm_max, f"{outdir}/fields/{prefix}_blobs_pos_filtered.png", blobs_psf)
        np.savetxt(f"{outdir}/fields/{prefix}_blobs_pos_filtered.tsv", blobs_psf, delimiter="\t")
        log.info(f"{prefix}: {blobs_psf.shape[0]} beads in the PSF")
    del field_max
    counts = {s: int(np.sum(status == s)) for s in dict.fromkeys(status)}
    log.info(f"Bead status: {counts}")

    #------------------------------------------------------------------
    # Assemble final PSF
    beads_final = np.array(beads_final)
    # Its easy enough to rerun, so no need to save this
    #imwrite(f"{outdir}/registered_beads.tiff",  beads_final)

    # Aggregate mean of final PSF
    psf = np.mean(beads_final, axis=0)
    imwrite(f"{outdir}/psf_raw_means.tiff",  psf)

    psf_final, psf_final_thresh = finalize_psf(psf, background_mask)

    imwrite(f"{outdir}/psf_centered_bg_rm{suffix}.tiff",  psf_final_thresh)
    imwrite(f"{outdir}/psf_centered{suffix}.tiff", psf_final)

    # Slice view of the background removed PSF. Without a voxel size in the metadata, plot in voxels
    if pixel_sizes is None or any(s is None for s in pixel_sizes):
        log.warning(f"No physical pixel sizes in the image metadata ({pixel_sizes}), plotting the PSF in voxels")
        pixel_sizes = (1, 1, 1)
    plot_psf_slices(psf_final_thresh, pixel_sizes, f"{outdir}/psf_slices_bg_rm{suffix}.png",
                    title=f"psf_centered_bg_rm{suffix}")

    # The below code saves a 5x and 6x downsampled version, this is no longer needed
    # #------------------------------------------------------------------
    # planes_to_keep=[]
    # planes_to_keep.append(round(psf_final_thresh.shape[0]/ 2))

    # for i in range(1, round(round(psf_final_thresh.shape[0]/6)/ 2)):
    #     planes_to_keep.append(round(psf_final_thresh.shape[0]/2) - (i*6))
    #     planes_to_keep.append(round(psf_final_thresh.shape[0]/2) + (i*6))

    # planes_to_keep.sort() 

    # psd_final_thresh_x = psf_final_thresh[planes_to_keep,:,]
    # psd_final_thresh_x = (psd_final_thresh_x / np.max(psd_final_thresh_x)) * np.iinfo(np.uint16).max
    # psd_final_thresh_x = float_to_16bit_unint(psd_final_thresh_x)

    # imwrite(f"{outdir}/psf_centered_bg_rm_6x_{suffix}.tiff",  psd_final_thresh_x)

    # #------------------------------------------------------------------
    # planes_to_keep=[]
    # planes_to_keep.append(round(psf_final_thresh.shape[0]/ 2))

    # for i in range(1, round(round(psf_final_thresh.shape[0]/5)/ 2)):
    #     planes_to_keep.append(round(psf_final_thresh.shape[0]/2) - (i*5))
    #     planes_to_keep.append(round(psf_final_thresh.shape[0]/2) + (i*5))

    # planes_to_keep.sort() 

    # psd_final_thresh_x = psf_final_thresh[planes_to_keep,:,]
    # psd_final_thresh_x = (psd_final_thresh_x / np.max(psd_final_thresh_x)) * np.iinfo(np.uint16).max
    # psd_final_thresh_x = float_to_16bit_unint(psd_final_thresh_x)

    # imwrite(f"{outdir}/psf_centered_bg_rm_5x_{suffix}.tiff",  psd_final_thresh_x)