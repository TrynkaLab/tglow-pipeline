#!/usr/bin/env python

from inspect import stack
import numpy as np
import tifffile as tiff
import pandas as pd
from tglow.io.tglow_io import AICSImageReader
from tglow.io.image_query import ImageQuery
import argparse
import logging
import matplotlib.pyplot as plt
import os
from tglow.utils.tglow_plot import plot_grey_as_magma, plot_registration_imgs, composite_images, plot_blobs, plot_histogram, plot_histogram_df
from skimage.registration import phase_cross_correlation
from scipy.ndimage import center_of_mass, shift
import copy
from skimage.filters import threshold_otsu
import tqdm
import random
from scipy.optimize import curve_fit
from scipy.ndimage import maximum_filter1d
# Same centring as the PSF (run_beads_to_psf.py sits next to this script, so it is importable)
from run_beads_to_psf import psf_center_of_mass, border_mask

# Logging
logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

#--------------------------------------------------------------
def plot_bead_slices_gaussian(stack, filename, pixel_width=0):
    """
    Plot and save orthogonal slices + Gaussian-fitted profiles to specified filename.
    Z-axis is vertical (y-axis) for XZ and YZ plots. Viridis colormap.
    """
    # Use basename for titles
    base_name = os.path.splitext(os.path.basename(filename))[0]
    z0, y0, x0 = stack.shape[0]//2, stack.shape[1]//2, stack.shape[2]//2
    
    # === Orthogonal Slices ===
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 5))
    
    # XY slice
    ax1.imshow(stack[z0], cmap='viridis', origin='lower')
    #ax1.plot(x0, y0, 'c*', markersize=15, markeredgewidth=2)
    ax1.set_title(f'{base_name}\nXY slice (Z={z0})')
    ax1.axis('tight')
    plt.colorbar(ax1.images[0], ax=ax1)
    
    # XZ slice - Z vertical (y-axis), X horizontal (x-axis)
    ax2.imshow(stack[:, y0, :], cmap='viridis', origin='lower', 
               extent=[0, stack.shape[2], 0, stack.shape[0]])
    #ax2.plot(x0, z0, 'c*', markersize=15, markeredgewidth=2)
    ax2.set_title(f'{base_name}\nXZ slice (Y={y0})')
    ax2.set_xlabel('X'); ax2.set_ylabel('Z')
    plt.colorbar(ax2.images[0], ax=ax2)
    
    # YZ slice - Z vertical (y-axis), Y horizontal (x-axis)
    ax3.imshow(stack[:, :, x0], cmap='viridis', origin='lower',
               extent=[0, stack.shape[1], 0, stack.shape[0]])
    #ax3.plot(y0, z0, 'c*', markersize=15, markeredgewidth=2)
    ax3.set_title(f'{base_name}\nYZ slice (X={x0})')
    ax3.set_xlabel('Y'); ax3.set_ylabel('Z')
    plt.colorbar(ax3.images[0], ax=ax3)
    
    plt.suptitle(f'PSF Orthogonal Slices - {base_name}', fontsize=16)
    plt.tight_layout()
    filename_slices = filename.replace('.png', '_slices') if '.png' in filename else f'{filename}_slices'
    #plt.savefig(f"{filename}.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{filename_slices}.pdf", format='pdf', bbox_inches='tight', dpi=300)
    plt.close(fig)
    
    # === Profiles with Gaussian Fits ===
    fig, (axz, axy, axx) = plt.subplots(1, 3, figsize=(15, 5))
    
    def extract_profile(stack, axis, pixel_width):
        z0, y0, x0 = stack.shape[0]//2, stack.shape[1]//2, stack.shape[2]//2
        half_width = pixel_width
        if axis == 0:
            slice_y = min(half_width, y0, stack.shape[1]-y0-1)
            slice_x = min(half_width, x0, stack.shape[2]-x0-1)
            return np.mean(stack[:, y0-slice_y:y0+slice_y+1, x0-slice_x:x0+slice_x+1], axis=(1,2))
        elif axis == 1:
            slice_z = min(half_width, z0, stack.shape[0]-z0-1)
            slice_x = min(half_width, x0, stack.shape[2]-x0-1)
            return np.mean(stack[z0-slice_z:z0+slice_z+1, :, x0-slice_x:x0+slice_x+1], axis=(0,2))
        else:
            slice_z = min(half_width, z0, stack.shape[0]-z0-1)
            slice_y = min(half_width, y0, stack.shape[1]-y0-1)
            return np.mean(stack[z0-slice_z:z0+slice_z+1, y0-slice_y:y0+slice_y+1, :], axis=(0,1))
    
    def fit_gaussian_profile(profile):
        """Fit Gaussian and return params, fitted curve, or None if fails."""
        if len(profile) < 5 or np.max(profile) <= 0:
            return None
        
        x = np.arange(len(profile))
        max_idx = np.argmax(profile)
        height_guess = profile[max_idx]
        center_guess = x[max_idx]
        sigma_guess = 2.0
        
        try:
            bounds = ([0, x[0], 0, -np.inf], [np.inf, x[-1], np.inf, np.inf])
            popt, _ = curve_fit(gaussian, x, profile, 
                              p0=[height_guess, center_guess, sigma_guess, 0],
                              bounds=bounds, maxfev=1000)
            fitted = gaussian(x, *popt)
            fwhm = 2.35482 * popt[2]  # FWHM = 2*sqrt(2*ln2)*sigma
            return popt, fitted, fwhm
        except:
            return None
    
    for axis, ax, title in [(0, axz, 'Z-profile'), (1, axy, 'Y-profile'), (2, axx, 'X-profile')]:
        profile = extract_profile(stack, axis, pixel_width)
        pos = np.arange(len(profile))
        
        # Plot data
        ax.plot(pos, profile, 'r-o', linewidth=2, markersize=4, label='Data')
        ax.axvline(len(profile)//2, color='c', linestyle='--', alpha=0.7, label='Center')
        
        # Gaussian fit
        fit_result = fit_gaussian_profile(profile)
        if fit_result is not None:
            popt, fitted, fwhm = fit_result
            ax.plot(pos, fitted, 'b-', linewidth=2, label=f'Gaussian fit\nFWHM={fwhm:.2f}px')
            # Mark half-max on fit
            half_max = fitted[np.argmax(fitted)] / 2
            ax.axhline(half_max, color='g', linestyle=':', alpha=0.8)
        else:
            ax.text(0.5, 0.5, 'Fit failed', transform=ax.transAxes, ha='center', va='center')
        
        ax.set_title(f'{base_name}: {title}')
        ax.legend()
        ax.grid(True, alpha=0.3)
    
    plt.suptitle(f'Bead profile + Gaussian Fits (pixel_width={pixel_width}) - {base_name}', fontsize=14)
    plt.tight_layout()
    profiles_fn = filename.replace('.png', '_profiles') if '.png' in filename else f'{filename}_profiles'
    #plt.savefig(f"{profiles_fn}.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{profiles_fn}.pdf", format='pdf', bbox_inches='tight', dpi=300)
    plt.close(fig)
    
    print(f"Plots saved:\n- Slices: {filename}\n- Profiles+Gaussian: {profiles_fn}")

def get_bead_crops_com(blobs_filtered, raw_img, xy_window):
    """
    Extract bead crops from raw image based on filtered blob coordinates, center them using
    center of mass, and return the list of centered bead crops, one per blob, in the same order.

    :param blobs_filtered: YX positions (and blob sigma) of where to crop the beads
    :param raw_img: the image array with the beads, zyx
    :param xy_window: window size in pixels to crop around each bead center
    """
    bead_crops = []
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

        cur_crop=raw_img[:,ymin:ymax, xmin:xmax]
        #cur_crop=cur_crop/np.max(cur_crop)
        bead_crops.append(cur_crop)
         
    log.info(f"Found {len(bead_crops)} raw beads in images")

    beads_final = []

    log.info("Centering bead crops on the center of mass")

    # Every bead: the blobs are the ones run_beads_to_psf.py put in the PSF, nothing is dropped here
    progress = tqdm.tqdm(total=len(bead_crops), desc="Centering beads", unit="bead")
    for img in bead_crops:
        progress.update(1)
        
        # Float, so the spline shift doesn't round / clip like it would in uint16
        img = img.astype(np.float64)

        # Centre of mass (z, y, x) of the bead's half max core, after subtracting the median of the
        # outer 10% border: the same as run_beads_to_psf.py uses to centre the PSF. (An Otsu
        # threshold can fall below the background, so the centre of mass is the middle of the crop)
        com = psf_center_of_mass(img, border_mask(img.shape[1:]))

        # Target center: the middle voxel, where fwhm() takes its profiles (shape // 2)
        center = np.array(img.shape) // 2

        # Shift stack to center (order=3 for cubic interpolation)
        centered = shift(img, center-com)
        beads_final.append(centered)

    return beads_final

def fwhm(stack, axis, pixel_width=0):
    """
    Calculate FWHM along specified axis from stack center, from a Gaussian fit (with offset) to
    the line profile. Assumes PSF peak is centered in middle of ZYX stack.
    
    Parameters:
    - stack: np.ndarray shape (Z, Y, X) 
    - axis: 0=Z, 1=Y, 2=X
    - pixel_width: int, pixels added to each side of center
    
    Returns: (FWHM in pixels, fit parameters), (nan, nan) if the fit fails
    """
    
    axes_coords = [np.arange(s) for s in np.array(stack.shape)]
    
    z0, y0, x0 = stack.shape[0]//2, stack.shape[1]//2, stack.shape[2]//2
    half_width = pixel_width
    
    # Extract line profile with averaging window
    if axis == 0:  # Z-axis
        slice_y = min(half_width, y0, stack.shape[1]-y0-1)
        slice_x = min(half_width, x0, stack.shape[2]-x0-1)
        profile = np.mean(stack[:, 
                               y0-slice_y:y0+slice_y+1, 
                               x0-slice_x:x0+slice_x+1], 
                         axis=(1,2))
        
    elif axis == 1:  # Y-axis  
        slice_z = min(half_width, z0, stack.shape[0]-z0-1)
        slice_x = min(half_width, x0, stack.shape[2]-x0-1)
        profile = np.mean(stack[z0-slice_z:z0+slice_z+1, :, x0-slice_x:x0+slice_x+1], 
                         axis=(0,2))
        
    else:  # X-axis
        slice_z = min(half_width, z0, stack.shape[0]-z0-1)
        slice_y = min(half_width, y0, stack.shape[1]-y0-1)
        profile = np.mean(stack[z0-slice_z:z0+slice_z+1, 
                               y0-slice_y:y0+slice_y+1, :], 
                         axis=(0,1))
    
    
    return fit_profile(profile, axes_coords[axis], init_sigma=2)

def gaussian(x, height, mu, sigma, offset=0):
    """1D Gaussian function: offset + height * exp(-(x-mu)^2 / (2*sigma^2))"""
    return offset + height * np.exp(-(x - mu)**2 / (2 * sigma**2))

def fit_profile(profile, x, init_sigma=2):
    """Fit Gaussian and return (FWHM, fit parameters); (nan, nan) if it can't be fitted."""
    if len(profile) < 5 or np.max(profile) <= 0:
        return np.nan, np.nan

    max_idx = np.argmax(profile)
    init_height = profile[max_idx]
    init_mu = x[max_idx]
    init_offset = 0

    try:
        # Bounds prevent nonsensical fits
        bounds = ([0, x[0], 0, -np.inf], [np.inf, x[-1], np.inf, np.inf])
        popt, _ = curve_fit(gaussian, x, profile, 
                            p0=[init_height, init_mu, init_sigma, init_offset],
                            bounds=bounds, maxfev=1000)
        sigma = popt[2]
        return 2.35482 * sigma, popt  # FWHM = 2 * sqrt(2*ln(2)) * sigma
    except:
        return np.nan, np.nan



if __name__ == "__main__":
    
    parser = argparse.ArgumentParser(description="Evaluate the FWHM of beads in images.")
    parser.add_argument('-i','--input', help='Base dir to input organized <plate>/<row>/<col>/<field>.ome.tiff')
    parser.add_argument('-p','--plate', help='Plate to process. Defaults to all detected plates.', nargs='+', default=None)
    parser.add_argument('-w','--well', help='Wells to process (at least one). A01 [A02 B03 ...]', nargs='+', required=True)
    parser.add_argument('--fields', help='Fields to use. <field #1> | [<field #1> <field #2> <field #n>]', nargs='+', default=None)
    parser.add_argument('-c','--channel', help="Channel to evaluate", required=True)
    parser.add_argument('-o','--output', help='Output folder')
    parser.add_argument('--window', help="xy distance to generate the PSF arround", default=16)
    parser.add_argument('--blobs', help="Path to the fields folder from run_beads_to_psf.py output", default=16)
    parser.add_argument('--pixel_size', help="Pixel size in microns", nargs='+', default=None)
    args = parser.parse_args()


    #------------------------------------------------------------------
    args.channel = int(args.channel)
    if args.pixel_size is not None:
        args.pixel_size = [float(x) for x in args.pixel_size]
        if len(args.pixel_size) != 3:
            raise ValueError("Pixel size must have 3 values: z y x in microns")
    
    
    #------------------------------------------------------------------
    os.makedirs(args.output, exist_ok=True)
    
    # Read the bead images
    reader = AICSImageReader(args.input,
                              plates_filter=args.plate,
                              fields_filter=args.fields)
    
    # Get the indexed image queries
    avail_iqs = [x for xs in reader.images.values() for x in xs]    
    i = 1
    
    # Array to save the individual blobcrops, and per crop its field and blob position
    final_beads = []
    bead_pos = []
    
    # Loop overal all images, and select the matching wells, read them, and fetch bead crops
    # Beads are registered against the first bead found
    for iq in avail_iqs:
        for well in args.well:
            if (iq.get_well_id() == well):
                
                #iq = ImageQuery(iq.plate, 5, 2, 1)
                iq.channel = args.channel
                log.info(f"Reading image: {iq.to_string()}")
                raw_img = reader.read_image(iq)   
                
                # The blobs run_beads_to_psf.py put in the PSF (fields/<well>_f<field>_blobs_pos_filtered.tsv).
                # All of them are measured: no further filtering here, so every row of fwhm_values.tsv
                # is a PSF bead and can be matched to bead_snr.tsv on field, y and x.
                # <well>_f<field>_ since psfgen pools wells; f<field>_ for older psfgen output
                prefix = f"{well}_f{iq.field}"
                blobpath = f"{args.blobs}/{prefix}_blobs_pos_filtered.tsv"
                if not os.path.exists(blobpath):
                    blobpath = f"{args.blobs}/f{iq.field}_blobs_pos_filtered.tsv"
                # psfgen writes an empty table for a field none of whose beads made it into the PSF
                blobs_filtered = np.loadtxt(blobpath, delimiter="\t", ndmin=2) if os.path.getsize(blobpath) > 0 else np.empty((0, 3))
                if blobs_filtered.shape[0] == 0:
                    log.info(f"No PSF beads in {blobpath}, skipping {prefix}")
                    continue

                beads = get_bead_crops_com(blobs_filtered, raw_img, args.window)
                final_beads.extend(beads)
                bead_pos.extend({"field": prefix, "y": y, "x": x} for y, x, _ in blobs_filtered)
                i += 1

    if len(final_beads) == 0:
        raise RuntimeError(f"No beads in the blob tables in {args.blobs}")

    #--------------------------------------------
    # Calculate FWHM for all beads from a Gaussian fit
    log.info(f"Calculating FWHM for all {len(final_beads)} beads")
    fwhm_cols = ['fwhm_gau_z_px', 'fwhm_gau_y_px', 'fwhm_gau_x_px']
    rows = []
    for bead in tqdm.tqdm(final_beads, desc="fwhm", unit="bead"):
        rows.append([fwhm(bead, axis=a)[0] for a in (0, 1, 2)])
    result = pd.concat([pd.DataFrame(bead_pos), pd.DataFrame(rows, columns=fwhm_cols)], axis=1)

    # Calculate the resolution in microns if pixel size is provided
    if args.pixel_size is not None:
        for a, ps in zip(('z', 'y', 'x'), args.pixel_size):
            result[f'fwhm_gau_{a}_micron'] = result[f'fwhm_gau_{a}_px'] * ps

    # Ensure numeric values
    for col in result.columns[3:]:
        result[col] = pd.to_numeric(result[col], errors='coerce')  # NaN for bad values

    # A failed fit or a profile that never drops to half max is NaN; the summary skips those
    stats = result.iloc[:, 3:].agg(['median', 'mean']).T
    stats['n_nan'] = result.iloc[:, 3:].isna().sum()
    log.info(f"FWHM over {len(result)} beads:\n{stats.round(3)}")

    result.to_csv(f"{args.output}/fwhm_values.tsv", sep="\t", index=False)

    if args.pixel_size is not None:
        plot_histogram_df(result[['fwhm_gau_z_micron', 'fwhm_gau_y_micron', 'fwhm_gau_x_micron']],
                        filename=f"{args.output}/fwhm_gau_histogram_micron",
                        title_prefix="FWHM Gaussian",
                        bins=50,
                        xlabel=f"FWHM microns - channel {args.channel}",
                        ylabel="Number of beads")
    else:
        plot_histogram_df(result[['fwhm_gau_z_px', 'fwhm_gau_y_px', 'fwhm_gau_x_px']],
                        filename=f"{args.output}/fwhm_gau_histogram_pixels",
                        title_prefix="FWHM Gaussian",
                        bins=50,
                        xlabel=f"FWHM pixels - channel {args.channel}",
                        ylabel="Number of beads")
        
    #--------------------------------------------
    # Plot 5 random bead profiles, named by their row in fwhm_values.tsv
    sample = random.sample(range(0, len(final_beads)), min(5, len(final_beads)))
    for i in sample:
        plot_bead_slices_gaussian(final_beads[i], pixel_width=0, filename=f"{args.output}/bead_{i}")

    
    