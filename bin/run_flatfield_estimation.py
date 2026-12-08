#!/usr/bin/env python 

import os
import sys
import argparse
import random
import numpy as np
import logging
import copy
import gc
import warnings
from types import SimpleNamespace
from tqdm import tqdm
from matplotlib import pyplot as plt
from tglow.io.compound_image_provider import CompoundImageProvider
from tglow.utils.tglow_utils import float_to_16bit_unint, load_flatfield_profile, save_flatfield_profile
from skimage.filters import threshold_otsu, threshold_multiotsu
from skimage.transform import downscale_local_mean, resize
from numpy.polynomial import polynomial as P
from sklearn.linear_model import RidgeCV
from tglow.io.perkin_elmer_parser import PerkinElmerParser


# Plot results from basicpy fit
def plot_basic_results(basic, filename):
    fig, axes = plt.subplots(1, 3, figsize=(9, 3))
    im = axes[0].imshow(basic.flatfield)
    fig.colorbar(im, ax=axes[0])
    axes[0].set_title("Flatfield")
    im = axes[1].imshow(basic.darkfield)
    fig.colorbar(im, ax=axes[1])
    axes[1].set_title("Darkfield")
    axes[2].plot(basic.baseline)
    axes[2].set_xlabel("Frame")
    axes[2].set_ylabel("Baseline")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    plt.close()

# Plot before and after of an imageset for a given index in the arrays
def plot_before_after(images, images_transformed, i, filename):
    
    images=images.astype(np.float32)
    images_transformed=images_transformed.astype(np.float32)
    images[images==0] = np.nan
    images_transformed[images_transformed==0] = np.nan

    cmap = plt.get_cmap('viridis').copy()

    # Set the color for NaN values (e.g., white)
    cmap.set_bad('darkgrey')

    fig, axes = plt.subplots(1, 2, figsize=(6, 3))
    im = axes[0].imshow(images[i], cmap=cmap)
    fig.colorbar(im, ax=axes[0])
    axes[0].set_title("Original")
    im = axes[1].imshow(images_transformed[i], cmap=cmap)
    fig.colorbar(im, ax=axes[1])
    axes[1].set_title("Corrected")
    fig.suptitle(f"frame {i}")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    plt.close()

# Plot before and after for two pre-picked images, useful for max projections
def plot_before_after_mp(images,images_transformed, filename, main="Max projected", zero_na=False):
    
    if zero_na:
        images=images.astype(np.float32)
        images_transformed=images_transformed.astype(np.float32)
        images[images==0] = np.nan
        images_transformed[images_transformed==0] = np.nan
    
    cmap = plt.get_cmap('viridis').copy()

    # Set the color for NaN values (e.g., white)
    cmap.set_bad('darkgrey')
    
    fig, axes = plt.subplots(1, 2, figsize=(6, 3))
    im = axes[0].imshow(images, cmap=cmap)
    fig.colorbar(im, ax=axes[0])
    axes[0].set_title("Original")
    im = axes[1].imshow(images_transformed, cmap=cmap)
    fig.colorbar(im, ax=axes[1])
    axes[1].set_title("Corrected")
    fig.suptitle(f"{main}")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    plt.close()


def plot_flatfield_evaluation(flatfield, image, image_corrected, filename):

    X=flatfield    
    Y=image
    Z=image_corrected
    
    f, ax = plt.subplots(2, 3, figsize=(12, 6))

    im = ax[0,0].imshow(X, cmap='inferno')
    ax[0,0].set_title('Flatfield')
    f.colorbar(im, ax=ax[0,0])

    im = ax[0,1].imshow(Y, cmap='inferno')
    ax[0,1].set_title('Raw image')
    f.colorbar(im, ax=ax[0,1])

    im = ax[0,2].imshow(Z, cmap='inferno')
    ax[0,2].set_title('Corrected image')
    f.colorbar(im, ax=ax[0,2])

    # Bins without any foreground are NaN, exclude them from the summaries and fits
    keep = np.isfinite(Y.flatten()) & np.isfinite(Z.flatten())
    if not np.any(keep):
        log.warning(f"No non-empty bins to evaluate, skipping {filename}")
        plt.close(f)
        return

    tmp = Z / np.nanmean(Z)

    im = ax[1,0].imshow(tmp, cmap='inferno')
    #im = ax[1,0].imshow(X/tmp, cmap='inferno')
    #ax[1,0].set_title('Flatfield / (corr / mean(corr))')
    ax[1,0].set_title('corr / mean(corr)')
    f.colorbar(im, ax=ax[1,0])

    # Uncorrected vs flatfield
    ax[1,1].scatter(X.flatten()[keep], Y.flatten()[keep], color="lightgrey")
    m, b = np.polyfit(X.flatten()[keep],  Y.flatten()[keep], 1)
    x_line = np.linspace(min(X.flatten()), max(X.flatten()), 100)
    ax[1,1].plot(x_line, np.repeat(np.mean(Y.flatten()[keep]), len(x_line)), color='black', linestyle='--')
    ax[1,1].plot(x_line, m * x_line + b, color='red', linestyle='--')
    ax[1,1].set_xlabel('Bin value of flatfield')
    ax[1,1].set_ylabel('Bin intensity')
    ax[1,1].set_title('Raw image')

    # Corrected vs X
    ax[1,2].scatter(X.flatten()[keep], Z.flatten()[keep], color="lightgrey")
    m, b = np.polyfit(X.flatten()[keep],  Z.flatten()[keep], 1)
    x_line = np.linspace(min(X.flatten()), max(X.flatten()), 100)
    ax[1,2].plot(x_line, np.repeat(np.mean(Z.flatten()[keep]), len(x_line)), color='black', linestyle='--')
    ax[1,2].plot(x_line, m * x_line + b, color='red', linestyle='--')
    ax[1,2].set_xlabel('Bin value of flatfield')
    ax[1,2].set_ylabel('Bin intensity')
    ax[1,2].set_title('Corrected image')

    f.tight_layout()
    f.savefig(filename, dpi=300)
    plt.close(f)

# With --all_planes (no --max_project) the provider returns whole stacks, as a list of planes (merge_n=1)
# or a ZYX array (merge_n>1). Split these so each plane is treated as a separate 2d image
def flatten_planes(imgs):
    out = []
    for img in imgs:
        if isinstance(img, list) or img.ndim == 3:
            out.extend(img)
        else:
            out.append(img)
    return out

# Otsu on log intensities after flooring low values, from measure_intensity_features_with_debris.py
def calculate_log_otsu(pixels, value_norm=256):
    """
    Calculate Otsu threshold after applying a minimum intensity floor
    and logarithmic transformation.

    Parameters
    ----------
    pixels : np.ndarray
        Image pixel intensities.
    value_norm : float
        Divisor used to define the minimum intensity floor.

    Returns
    -------
    otsu_threshold : float
        Otsu threshold converted back to the original intensity scale.
    """
    pixels = np.asarray(pixels, dtype=float)

    # Remove invalid pixels
    pixels = pixels[np.isfinite(pixels) & (pixels != 0)]

    # Replace low values with noise_min
    orig_min = np.min(pixels)
    orig_max = np.max(pixels)

    noise_min = orig_min + (orig_max - orig_min) / value_norm + np.finfo(pixels.dtype).eps

    # Cap the minimum value and take the log
    data_log = pixels.copy()
    data_log[data_log < noise_min] = noise_min
    data_log = np.log(data_log)

    # Calculate Otsu on log-transformed data
    otsu_log = threshold_otsu(data_log, nbins=5000)

    # Convert threshold back to original intensity scale
    otsu_threshold = np.exp(otsu_log)

    return otsu_threshold

# Summarise thresholded images into one value per bin_size x bin_size spatial bin, pooling the foreground
# (non-zero) pixels of all images. Works strip by strip so only one row of bins is in memory at a time
def bin_statistic(imgs, bin_size, stat="median", trim=0.1, min_pixels=50):

    H, W = imgs[0].shape
    if H % bin_size != 0 or W % bin_size != 0:
        valid = [b for b in range(2, min(H, W) + 1) if H % b == 0 and W % b == 0 and b <= 100]
        raise ValueError(f"--bin_size {bin_size} does not evenly divide image shape {(H, W)}. Valid options up to 100: {valid}")

    nby, nbx = H // bin_size, W // bin_size
    values = np.full((nby, nbx), np.nan, dtype=np.float32)
    counts = np.zeros((nby, nbx), dtype=np.int64)

    for by in range(nby):
        rows = slice(by * bin_size, (by + 1) * bin_size)

        # (N, bin_size, W) -> (nbx, N * bin_size * bin_size), one row of pixels per bin
        strip = np.stack([img[rows] for img in imgs]).astype(np.float32)
        strip = strip.reshape(len(imgs), bin_size, nbx, bin_size).transpose(2, 0, 1, 3).reshape(nbx, -1)
        strip[strip == 0] = np.nan
        counts[by] = np.sum(~np.isnan(strip), axis=1)

        # Empty bins give all-NaN rows, these are dropped below so silence the warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            if stat == "mean":
                values[by] = np.nanmean(strip, axis=1)
            elif stat == "median":
                values[by] = np.nanmedian(strip, axis=1)
            elif stat == "trimmed":
                for bx in range(nbx):
                    cur = np.sort(strip[bx][~np.isnan(strip[bx])])
                    k = int(len(cur) * trim)
                    cur = cur[k:len(cur) - k]
                    if len(cur) > 0:
                        values[by, bx] = np.mean(cur)
            else:
                raise ValueError(f"Unknown bin statistic {stat}")

    values[counts < min_pixels] = np.nan
    ndropped = np.sum(np.isnan(values))
    log.info(f"Binned {len(imgs)} images into {nby}x{nbx} bins of {bin_size}px using the {stat}, dropped {ndropped} bins with < {min_pixels} foreground pixels")
    if ndropped > 0.25 * values.size:
        log.warning(f"{ndropped} of {values.size} bins dropped, consider more images, a larger --bin_size or a lower --bin_min_pixels")

    return values

# Plot the binned statistic, the polynomial evaluated at the bin centres and their relative residual
def plot_binned_fit(bin_values, fit_at_bins, filename):

    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad('darkgrey')
    cmap_res = plt.get_cmap('RdBu_r').copy()
    cmap_res.set_bad('darkgrey')

    residual = bin_values / fit_at_bins - 1
    lim = np.nanmax(np.abs(residual))

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5))
    im = axes[0].imshow(bin_values, cmap=cmap)
    fig.colorbar(im, ax=axes[0])
    axes[0].set_title("Bin statistic")
    im = axes[1].imshow(fit_at_bins, cmap=cmap, vmin=np.nanmin(bin_values), vmax=np.nanmax(bin_values))
    fig.colorbar(im, ax=axes[1])
    axes[1].set_title("Polynomial fit")
    im = axes[2].imshow(residual, cmap=cmap_res, vmin=-lim, vmax=lim)
    fig.colorbar(im, ax=axes[2])
    axes[2].set_title("bin / fit - 1")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    plt.close(fig)

# Logging
logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.INFO)

class FlatFieldTrainer():
    
    def __init__(self, path, output_dir, output_prefix,  channel,  nimg, merge_n, tune, fit_darkfield, all_planes=False, max_project=False, plates=None, fields=None, planes=None, threshold=False, threshold_mode="otsu_log", autosegment=False, plot=False, blacklist=None, pseudoreplicates=None, pseudoreplicates_test=None, nimg_validate=0, bins=20, bin_stat="mean", bin_size=20, bin_trim=0.1, bin_min_pixels=50):
        
        # Class to read images
        self.provider = CompoundImageProvider(path, nimg,  channel, blacklist, plates, fields, planes, pseudoreplicates, merge_n, max_project, all_planes)
        self.channel = channel
        
        self.nimg=nimg
        self.merge_n=merge_n
        self.nimg_validate=nimg_validate
        self.pseudoreplicates=pseudoreplicates
        self.pseudoreplicates_validate=pseudoreplicates_test
        self.all_planes=all_planes
        self.tune=tune
        self.fit_darkfield=fit_darkfield
        
        self.output_dir=output_dir
        self.output_prefix=output_prefix
    
        self.threshold=threshold
        self.threshold_mode=threshold_mode
        self.autosegment=autosegment
        self.plot=plot
        self.bins=bins

        # Binned POLY fitting, none keeps the block mean fit
        self.bin_stat=bin_stat
        self.bin_size=bin_size
        self.bin_trim=bin_trim
        self.bin_min_pixels=bin_min_pixels
        
        # Output
        self.out = f"{self.output_dir}/{self.output_prefix}_ch{str(self.channel)}"
        
            
    def train_basicpy(self):

        # Only mode that needs to actually fit a model, so keep basicpy an optional dependency
        try:
            from basicpy import BaSiC
        except ImportError as e:
            raise RuntimeError("--mode BASICPY requires the 'basicpy' package. Install it with: pip install basicpy") from e

        # Read random images possibly as compound
        training_imgs = flatten_planes(self.provider.fetch_training_images())

        # Gather the weights
        if self.threshold:
            weights=[]
            k=0
            for img in training_imgs:
                threshold = threshold_otsu(img)
                log.debug(f"Threshold for img {k} = {threshold}")
                weights.append(img>threshold)
                k = k+1
            weights = np.array(weights)
        else:
            weights = None
    
        # Convert into 3d numpy array
        merged = np.array(training_imgs)
        log.info(f"Read training files into array of shape {str(merged.shape)}")

        # Init basicpy object with
        basic = BaSiC(get_darkfield=self.fit_darkfield,
                      autosegment=self.autosegment,
                      working_size=128)

        log.debug("Tuning parameters:")
        log.debug(basic.resize_params)
        log.debug(basic.working_size)

        # Optimize parameters
        if self.tune:
            log.info("Tuning model")

            init_params = {"smoothness_flatfield": 2}
            search_space = {"smoothness_flatfield": list(np.logspace(-0.5, 1.5, 15))}

            if self.fit_darkfield:
                init_params.update({
                    "smoothness_darkfield":  1e-3, 
                    "sparse_cost_darkfield":  1e-3
                })
                
                # Matches the basicpy autotune defaults, so the search space includes the init values
                search_space.update({
                    "smoothness_darkfield":  [0] + list(np.logspace(-3, 1, 15)),
                    "sparse_cost_darkfield":  [0] + list(np.logspace(-3, 1, 15))
                })
            
            basic.autotune(merged,
                           fitting_weight=weights,
                           #n_iter=200,
                           #histogram_qmin=0.05,
                           #histogram_qmax=0.95,
                           early_stop_torelance=1e-7,
                           search_space=search_space,
                           init_params=init_params,
                           early_stop_n_iter_no_change=25)
        
        # Fit parameters
        log.info("Fitting model")
        basic.fit(merged,
                fitting_weight=weights)
        
        if not os.path.exists(self.out):
            os.makedirs(self.out)
    
        basic.save_model(self.out, overwrite=True)

        if self.plot:
            log.info("Plotting results")
            self.plot_results(basic, merged)
            
        del training_imgs
        del merged 
        gc.collect()
            
        if self.nimg_validate > 0:
            log.info("Running validation on new imageset")
            self.evaluate_flatfield(basic.flatfield, basic.darkfield, self.bins)


    def train_polynomial(self, use_ridge, degree=3, log_trans=False):

        training_imgs = self.fetch_images(self.provider)

        if self.bin_stat != "none":
            final_fit = self.fit_binned(training_imgs, use_ridge=use_ridge, degree=degree, log_trans=log_trans)
        else:
            final_fit = self.fit_block_mean(training_imgs, use_ridge=use_ridge, degree=degree, log_trans=log_trans)

        # Normalize flatfield to mean
        flatfield = final_fit / np.mean(final_fit)
        
        log.info("Done, saving output")
        
        # convert to 3d numpy array
        merged = np.array(training_imgs, copy=True)
        del training_imgs
        gc.collect()
        
        self.create_output(flatfield, merged)
        
        del merged
        gc.collect()

        if self.nimg_validate > 0:
            log.info("Running validation on new imageset")
            self.evaluate_flatfield(flatfield, None, self.bins)
        
        log.info("Done, successfully completed")


    def train_pe_index(self, pe_index):
        
        pe_channel = str(int(self.channel)+1)
        parser = PerkinElmerParser(pe_index)
        parser.parse_flatfields(channel=pe_channel)
        
        if (str(pe_channel) not in parser.flatfields.keys()):
            raise ValueError(f"Channel {pe_channel} (ch {self.channel}) not found in PE index among {parser.flatfields.keys()}")
        
        flatfield = parser.flatfields[pe_channel]['flatfield']
        
        # Normalize flatfield to mean
        # Assumed to be already meaned, hence commented
        #flatfield = flatfield / np.mean(flatfield)
        
        log.info("Done, saving output")
        if self.plot:
            log.info("PE mode has no training images, skipping example plots")
        self.plot = False
        self.create_output(flatfield, None)
        
        if self.nimg_validate > 0:
            log.info("Running validation on new imageset")
            self.evaluate_flatfield(flatfield, None, self.bins)
        
        log.info("Done, successfully completed")


    def fetch_images(self, provider):
        # Read random images possibly as compound
        training_imgs = flatten_planes(provider.fetch_training_images())

        if self.threshold:
            i=0
            pb = tqdm(total=len(training_imgs), desc='Threshold', unit='image')
            while i < len(training_imgs): 
                
                # Remove outliers/saturated pixels prior to thresholding
                thresh_img=training_imgs[i]
                
                # Remove saturated pixels
                thresh_img[thresh_img == np.iinfo(thresh_img.dtype).max] = 0
                
                if self.threshold_mode == "otsu_log":
                    thresh = calculate_log_otsu(thresh_img)
                else:
                    # 2 class otsu (via multiotsu), convert to float to allow proper histogramming
                    # Otherwise it attempts to fit on a 65k intensity histogram
                    thresh_img = thresh_img.astype(np.float32)
                    thresh = threshold_multiotsu(thresh_img, classes=2, nbins=5000)[0]

                    # Scale down the threshold by 4x to make it more lenient
                    thresh = thresh/4

                training_imgs[i][training_imgs[i] < thresh] = 0
                i+=1
                pb.update(1)
            pb.close()
            
        return training_imgs

    
    def test(self, model_dir):
        
        log.info("Loading previous flatfield")
        basic = load_flatfield_profile(model_dir)
        
        if self.nimg_validate > 0:
            log.info("Running validation on new imageset")
            self.evaluate_flatfield(basic.flatfield, basic.darkfield, self.bins)

        log.info("Done, successfully completed")


    def fit_block_mean(self, training_imgs, use_ridge=False, degree=0, log_trans=False, downscale=4):

        # TODO: downscale_local_mean zero pads edge blocks when the image is not divisible by downscale, biasing edges low.
        # Could use block_reduce(img.astype(np.float32), (downscale, downscale), func=np.nanmean, cval=np.nan) to average over real pixels only

        # Combine the block means of all images into one flat vector and fit a single model
        tmp = downscale_local_mean(training_imgs[0], (downscale, downscale))
        Y, X = np.mgrid[:tmp.shape[0], :tmp.shape[1]]
        y_flat = Y.flatten()
        x_flat = X.flatten()
            
        # Size from what was actually loaded, the provider can return more or fewer than nimg
        nimg = len(training_imgs)
        arr_size=tmp.shape[0] * tmp.shape[1]
            
        log.debug(f"Creating new flat array of size: {arr_size*nimg} of approx {(arr_size*nimg*2)/ float(1024*1024)} mb")
        x = np.empty(tmp.shape[0] * tmp.shape[1] * nimg, dtype=np.uint16)
        y = np.empty(tmp.shape[0] * tmp.shape[1] * nimg, dtype=np.uint16)
        z = np.empty(tmp.shape[0] * tmp.shape[1] * nimg, dtype=np.uint16)
        
        start = 0
        for img in training_imgs:
            if downscale > 1:
                log.debug(f"Downscaling images by {downscale}x")
                cur_img = downscale_local_mean(img, (downscale, downscale))
            else:
                cur_img = img
            
            x[start:start+arr_size] = x_flat
            y[start:start+arr_size] = y_flat
            z[start:start+arr_size] = cur_img.flatten()
            start += arr_size
            
        log.info(f"Read images into single flat array of length {len(z)}, last value x/y/i  {x[len(x)-1]}/ {y[len(y)-1]} / {z[len(z)-1]}")
        
        # Scale xy
        x = x/np.max(x)
        y = y/np.max(y)
        
        coeffs = self.fit_poly(x,y,z,
                      trim_quantile=0,
                      use_ridge=use_ridge,
                      remove_zeroes=True,
                      degree=degree,
                      log_trans=log_trans)
        
        # Scale xy
        X = X/np.max(X)
        Y = Y/np.max(Y)
        
        z_fit = P.polyval2d(X, Y, coeffs)
        
        if log_trans:
            z_fit = np.power(2, z_fit, out=z_fit)

        # Upsize back to the full image with bilinear interpolation
        if downscale > 1:
            z_fit = resize(z_fit,
                training_imgs[0].shape,
                order=1,
                mode="edge")

        return z_fit


    def fit_binned(self, training_imgs, use_ridge=False, degree=0, log_trans=False):

        H, W = training_imgs[0].shape
        bin_values = bin_statistic(training_imgs, self.bin_size, stat=self.bin_stat, trim=self.bin_trim, min_pixels=self.bin_min_pixels)
        nby, nbx = bin_values.shape

        # Bin centres in full image pixel units, normalised the same way as the full grid below
        yc = ((np.arange(nby) + 0.5) * self.bin_size - 0.5) / (H - 1)
        xc = ((np.arange(nbx) + 0.5) * self.bin_size - 0.5) / (W - 1)
        Yb, Xb = np.meshgrid(yc, xc, indexing="ij")
        keep = np.isfinite(bin_values)

        # PE poly (degree <= 0) has 15 terms, the full model (degree + 1)^2
        ncoef = 15 if degree <= 0 else (degree + 1) ** 2
        if np.sum(keep) < ncoef:
            raise ValueError(f"Only {np.sum(keep)} bins left after filtering, need at least {ncoef} to fit the polynomial. Use more images, a larger --bin_size or a lower --bin_min_pixels")

        coeffs = self.fit_poly(Xb[keep], Yb[keep], bin_values[keep],
            trim_quantile=0,
            use_ridge=use_ridge,
            remove_zeroes=False,
            degree=degree,
            log_trans=log_trans)

        if self.plot:
            fit_at_bins = P.polyval2d(Xb, Yb, coeffs)
            if log_trans:
                fit_at_bins = np.power(2, fit_at_bins)
            os.makedirs(self.out, exist_ok=True)
            plot_binned_fit(bin_values, fit_at_bins, f"{self.out}/binned_fit.png")

        # Evaluate directly on the full resolution grid, no resize needed
        Y, X = np.mgrid[:H, :W]
        X = X / (W - 1)
        Y = Y / (H - 1)
        z_fit = P.polyval2d(X, Y, coeffs)

        if log_trans:
            z_fit = np.power(2, z_fit, out=z_fit)

        return z_fit


    def fit_poly(self, x, y, z, trim_quantile=0, use_ridge=False, remove_zeroes=True, degree=2, log_trans=False):
        
        nobs_in = len(z)

        if remove_zeroes:
            keep = z != 0
            x = x[keep]
            y = y[keep]
            z = z[keep]
            log.info(f"Removed {nobs_in - len(z)} zero values")

        if trim_quantile != 0:
            q = np.quantile(z, trim_quantile)
            keep = z < q
            log.info(f"Removed {len(z) - sum(keep)} >q{trim_quantile} (<{q}) values.")
            x = x[keep]
            y = y[keep]
            z = z[keep]
        
        #z = (z - np.mean(z)) / np.std(z)
        ptotal=len(z) / nobs_in
        log.info(f"Fitting model with {len(z)} values")
        if (ptotal < 0.05):
            log.warning("Fewer than 5% of pixel values left after filtering")
    
        if log_trans:
            # Drop non-positive values as log2 is undefined for them
            keep = z > 0
            if not np.all(keep):
                log.info(f"Removed {len(z) - np.sum(keep)} non-positive values prior to log2 transform")
                x = x[keep]
                y = y[keep]
                z = z[keep]
            log.info(f"Log2 transforming intensity values")
            z = np.log2(z)
    
        if degree <= 0:
            # The cellprofiler model
            # 1 + x2 + y2  + x*y + x + y 
            #design_matrix = np.column_stack((np.ones(len(x)), x*x, y*y, x*y, x, y))
            
            # 4 degree poly PE
            # sourced: https://forum.image.sc/t/how-to-use-illumination-correction-file-from-perkin-elmer-operetta-microscope-outside-of-harmony-in-imagej-or-cellprofiler-instead/31650/8
            # 1 + [x + y] + [xy + x^2 + y^2] + [x^3 + x^2*y + y^2*x + y^3] + [x^4 + x^3*y + x^2*y^2 + y^3*x + y^4]
            design_matrix = np.column_stack((np.ones(len(x)),
                                            x, y, 
                                            x*y, x**2, y**2,
                                            x**3, (x**2)*y, (y**2)*x, y**3,
                                            x**4, (x**3)*y, (x**2)*(y**2), (y**3)*x, y**4))
        else:
            # Alternative full model, has all possible permutations
            # 1 + y + y^2 + x + x*y + x*y^2 + x^2 + x^2*y + x^2*y^2 ...
            design_matrix = P.polyvander2d(x, y, [degree, degree])
        
        if use_ridge:
            model = RidgeCV(alphas=np.logspace(-6, 6, 13), cv=10, fit_intercept=False)
            fit = model.fit(design_matrix, z)
            coef_tmp = fit.coef_
            log.info(f"Best alpha: {fit.alpha_} r2: {fit.best_score_}")   
        else:
            # OLS    
            coef_tmp, residuals, rank, s = np.linalg.lstsq(design_matrix, z, rcond=None)

        # CPR 2d poly
        # 2D matrix, where rows are the power of X and cols are the power of Y
        #coeffs = np.zeros((3, 3))
        #coeffs[0,0] = coef_tmp[0]
        #coeffs[2,0] = coef_tmp[1]
        #coeffs[0,2] = coef_tmp[2]
        #coeffs[1,1] = coef_tmp[3]
        #coeffs[1,0] = coef_tmp[4]
        #coeffs[0,1] = coef_tmp[5]

        if degree <= 0:
            # PE 4d poly
            # 1 + [x + y] + [xy + x^2 + y^2] + [x^3 + x^2*y + y^2*x + y^3] + [x^4 + x^3*y + x^2*y^2 + y^3*x + y^4]
            coeffs = np.zeros((5, 5))
            coeffs[0,0] = coef_tmp[0] # intercept
            coeffs[1,0] = coef_tmp[1] # x
            coeffs[0,1] = coef_tmp[2] # y
            coeffs[1,1] = coef_tmp[3] # xy
            coeffs[2,0] = coef_tmp[4] # x^2
            coeffs[0,2] = coef_tmp[5] # y^2
            coeffs[3,0] = coef_tmp[6] # x^3
            coeffs[2,1] = coef_tmp[7] # x^2*y 
            coeffs[1,2] = coef_tmp[8] # y^2*x 
            coeffs[0,3] = coef_tmp[9] # y^3
            coeffs[4,0] = coef_tmp[10] # x^4  
            coeffs[3,1] = coef_tmp[11] # x^3*y
            coeffs[2,2] = coef_tmp[12] # x^2*y^2
            coeffs[1,3] = coef_tmp[13] # y^3*x
            coeffs[0,4] = coef_tmp[14] # y^4
        else:
            # OR when using full model
            coeffs = coef_tmp.reshape((degree + 1, degree + 1))

        return(coeffs)

    
    def evaluate_flatfield(self, flatfield, darkfield=None, bins=20):

        # Binning reshapes the image into bins x bins blocks, so both dims must be divisible by bins
        if flatfield.shape[0] % bins != 0 or flatfield.shape[1] % bins != 0:
            valid = [b for b in range(2, min(flatfield.shape) + 1) if flatfield.shape[0] % b == 0 and flatfield.shape[1] % b == 0 and b <= 100]
            raise ValueError(f"--bins {bins} does not evenly divide image shape {flatfield.shape}. Valid options up to 100: {valid}")

        if darkfield is None:
            darkfield = np.zeros_like(flatfield)

        # Test mode never writes a model, so the output dir may not exist yet
        os.makedirs(self.out, exist_ok=True)

        # TODO: validation images are sampled with replacement from the same pool as training, so can overlap with it.
        # Excluding training images needs CompoundImageProvider (tglow-core) to track which images it sampled
        provider = copy.copy(self.provider)

        provider.pseudoreplicates = self.pseudoreplicates_validate
        provider.nimg = self.nimg_validate

        log.info("Reading images for validation")
        imgs = self.fetch_images(provider)

        X = flatfield
        D = darkfield

        # Convert straight from the list to float32 and free the list, avoids holding extra uint16 copies of the stack
        Y = np.array(imgs, dtype=np.float32)
        del imgs
        Y[Y==0] = np.nan
        
        if self.threshold:
            # Before/after correction for the first few images, capped at the number loaded
            n_plot = min(3, Y.shape[0])
            Y_corr = (Y[:n_plot] - D[np.newaxis]) / X[np.newaxis]
            for i in range(n_plot):
                plot_before_after(Y[:n_plot], Y_corr, i, filename=f"{self.out}/model_evaluation_thresh_{i}_nimg_{self.nimg_validate}_nbin_{bins}.png")

        Y = np.nanmean(Y, axis=0)
        Z = Y
        Z = Z.astype(np.float32)
        Z = (Z - D) / X

        # Copy so Y keeps its NaNs for the binned nanmean below
        Y_plot = Y.copy()
        Y_plot[np.isnan(Y_plot)] = 0
        Z_plot = Z.copy()
        Z_plot[np.isnan(Z_plot)] = 0
        plot_before_after_mp(Y_plot, Z_plot, filename=f"{self.out}/model_evaluation_pre_post_nimg_{self.nimg_validate}_nbin_{bins}.png")
        
        # Reshape into bins and take the mean
        #X = X.reshape(bins, int(X.shape[0] / bins), bins, int(X.shape[1]/bins)).nanmean(3).nanmean(1)
        #Y = Y.reshape(bins, int(Y.shape[0] / bins), bins, int(Y.shape[1]/bins)).nanmean(3).nanmean(1)
        
        X = X.reshape(bins, int(X.shape[0] / bins), bins, int(X.shape[1]/bins))
        X = np.nanmean(X, axis=3)
        X = np.nanmean(X, axis=1)
        
        Y = Y.reshape(bins, int(Y.shape[0] / bins), bins, int(Y.shape[1]/bins))
        Y = np.nanmean(Y, axis=3)
        Y = np.nanmean(Y, axis=1)

        D = D.reshape(bins, int(D.shape[0] / bins), bins, int(D.shape[1]/bins))
        D = np.nanmean(D, axis=3)
        D = np.nanmean(D, axis=1)

        # Calculate the correction
        Z = Y
        Z = Z.astype(np.float32)
        Z = (Z - D) / X
                
        plot_flatfield_evaluation(X, Y, Z, filename=f"{self.out}/model_evaluation_nimg_{self.nimg_validate}_nbin_{bins}.png")
        

    def create_output(self, flatfield, merged):
        
        log.info(f"Flatfield min: {np.min(flatfield)} max: {np.max(flatfield)} median: {np.median(flatfield)}")

        darkfield = np.zeros_like(flatfield)

        if merged is None:
            baseline = 1
        else:
            baseline = np.mean(merged, axis=(1,2))

        # Save in the same on-disk format basicpy uses, to keep it compatible with the pipeline
        save_flatfield_profile(self.out, flatfield, darkfield, baseline=baseline, overwrite=True)
        basic = SimpleNamespace(flatfield=flatfield, darkfield=darkfield, baseline=baseline)
        plot_basic_results(basic, self.out + "/flat_and_darkfield.png")

        log.info("Output saved")
        
        if self.plot:
            self.plot_results(basic, merged)
            log.info("Plots saved")

        
    def apply_transform(self, basic, images):
        im_float = images.astype(np.float32)
        output = (im_float - basic.darkfield[np.newaxis]) / basic.flatfield[np.newaxis]
        return(output)
        
        
    def plot_results(self, basic, merged):
        
        plot_max = 5
        
        # Apply correction
        merged_corrected = self.apply_transform(basic, merged)

        # Convert data back to original 16bit uint
        merged_corrected = float_to_16bit_unint(merged_corrected)
        
        # Plot results
        #plot_basic_results(basic, self.out + "/flat_and_darkfield.png")
        plot_before_after_mp(np.max(merged, axis=0), np.max(merged_corrected, axis=0), filename=self.out + "/all_imgs_max_proj_pre_post.png")
        
        # Plot before and after for first 5 images, or as many as are available
        if merged_corrected.shape[0] < plot_max:
            plot_max = merged_corrected.shape[0]
        
        i = 0
        while i < plot_max:
            plot_before_after(merged, merged_corrected, i, filename=self.out + f"/img{i}_pre_post.png")
            i += 1

    

if __name__ == "__main__":
    
    # CLI 
    parser = argparse.ArgumentParser(description="Train a basicpy model on raw HCI images organized into <plate>/<row>/<col>/<field>.ome.tiff stacks with CZYX")
    parser.add_argument('-i','--input', help='Base dir to input organized <plate>/<row>/<col>/<field>.ome.tiff', required=True)
    parser.add_argument('-o','--output', help='Output folder', required=True)
    parser.add_argument('--blacklist', help='TSV file with "<plate>  <well>" on each row describing what to ignore', default=None)
    parser.add_argument('--output_prefix', help='Output prefix name', default="flatfields")
    parser.add_argument('--no_tune', help="[BP only] Do not tune the basicpy model", action='store_true', default=False)
    parser.add_argument('--fit_darkfield', help="[BP only] Fit the darkfield component. For tglow not recommended", action='store_true', default=False)
    parser.add_argument('--nimg', help="Number of random images to train on. Sampled with replacement", type=int, required=True)
    parser.add_argument('--nimg_test', help="Number of random images to evaluate the final flatfield on. Set to 0 to not evaluate.", type=int, default=0, required=False)
    parser.add_argument('--merge_n', help="Number of images to combine into one --nimg times", type=int, default=1)
    parser.add_argument('--pseudoreplicates', help="Number of pseudoreplicates to generate. Pseudoreplicate is a compound from --merge_n images samples from --nimg read images", type=int, default=0)
    parser.add_argument('--pseudoreplicates_test', help="As --pseudoreplicates, but for the testset", type=int, default=0)
    parser.add_argument('-p','--plate', help='Plate to process. Defaults to all detected plates.', nargs='+', default=None)
    parser.add_argument('-c','--channel', help="Channel number to correct, zero indexed", required=True)
    parser.add_argument('--fields', help='Fields to use. Defaults to use all fields.', nargs='+', default=None)
    parser.add_argument('--all_planes', help="Instead of randomly picking one plane for a stack, use them all", action='store_true', default=False)
    parser.add_argument('--max_project', help="Calculate flatfields on max projections. Automatically activates --all_planes", action='store_true', default=False)
    parser.add_argument('--threshold', help="For POLY, use multi-otsu to only fit the polynomial on foreground pixels. For BP Use Otsu threshold to set fitting_weight from basicpy to 1 for foreground and 0 for background. This conceptually the inverse of the autosegmentation", action='store_true', default=False)
    parser.add_argument('--threshold_mode', help="[POLY and validation] Threshold used with --threshold. otsu: 2 class otsu divided by 4, more lenient for sparse foreground but can let background through for dim signal. otsu_log: otsu on log intensities after flooring low values, as in measure_intensity_features_with_debris.py", choices=["otsu", "otsu_log"], default="otsu_log")
    parser.add_argument('--autosegment', help="[BP only] Enable basicpy autosegment option", action='store_true', default=False)
    parser.add_argument('--plot', help="Plot basicpy results", action='store_true', default=False)
    parser.add_argument('--mode', help='The mode to run in BASICPY | POLY | PE', choices=["BASICPY", "POLY", "PE"], default="BASICPY")
    parser.add_argument('--ridge', help="Use ridge regression instead of OLS for POLY", action='store_true', default=False)
    parser.add_argument('--bins', help="The number of 2d bins to use in validating. Must evenly divide the image size, e.g. 10, 20, 40 for 2160 px. Use a lower number for sparse images", type=int, default=20, required=False)
    parser.add_argument('--pe_index', help="PerkinElmer index.xml file to extract flatfields when --mode PE", default=None, required=False)
    parser.add_argument('--degree', help="[POLY only] The degree for the polynomial. If set to zero, uses PE poly (see docs)", type=int, default=0)
    parser.add_argument('--log_trans', help="[POLY only] Fit the polynomial on log2 transformed intensities. Non-positive pixels are dropped", action='store_true', default=False)
    parser.add_argument('--bin_stat', help="[POLY only] Fit the polynomial on one value per spatial bin, pooling the foreground pixels of all images, instead of 4x4 block means. none uses the previous 4x4 block mean fit", choices=["none", "mean", "median", "trimmed"], default="mean")
    parser.add_argument('--bin_size', help="[POLY only] Bin edge in px for --bin_stat, must evenly divide the image size", type=int, default=20)
    parser.add_argument('--bin_trim', help="[POLY only] Fraction trimmed from each end within a bin for --bin_stat trimmed", type=float, default=0.1)
    parser.add_argument('--bin_min_pixels', help="[POLY only] Bins with fewer foreground pixels (over all images) are left out of the fit with --bin_stat", type=int, default=50)
    parser.add_argument('--flatfield', help="[TEST] Path to previous results", default=None)
    parser.add_argument('--seed', help="Seed for the random image/plane sampling, set for reproducible flatfields. Defaults to unseeded", type=int, default=None)
    parser.add_argument('--verbose', help="Set log level to DEBUG", action='store_true', default=False)

    args = parser.parse_args()

    if args.verbose:
        log.setLevel(logging.DEBUG)
    
    # Image sampling happens in CompoundImageProvider through the global random module,
    # numpy seeded too for anything downstream drawing from np.random
    if args.seed is not None:
        random.seed(args.seed)
        np.random.seed(args.seed)
    
    input_dir=args.input
        
    # Set subfolders to process
    if args.plate == None:
        plates=[ name for name in os.listdir(input_dir) if os.path.isdir(os.path.join(input_dir, name)) ]
    else:
        plates=args.plate
    
    # If max projecting all_planes also needs to be true so the full stack is read
    # This is also forced in the constructor, but this is so its printed well here
    # TODO: make the printing a method
    if args.max_project:
        args.all_planes=True
    
    print("-----------------------------------------------------------")
    print("Input plates:\t" + str(plates))
    print("Input fields:\t" + str(args.fields))
    #print("Input planes:\t" + str(args.planes))    
    print("Input:\t\t" + input_dir)
    print("Output:\t\t" + args.output)
    print("Output pre:\t" + args.output_prefix)
    print("channel:\t" + str(args.channel))
    print("n img:\t\t" + str(args.nimg))
    print("n img validate:\t" + str(args.nimg_test))
    print("tune basicpy:\t" + str(not args.no_tune))
    print("merge n:\t" + str(args.merge_n))
    print("darkfield:\t" + str(args.fit_darkfield))
    print("max project:\t" + str(args.max_project))
    print("threshold:\t" + str(args.threshold))
    print("threshold mode:\t" + str(args.threshold_mode))
    print("autosegment:\t" + str(args.autosegment))
    print("plot:\t" + str(args.plot))
    print("blacklist:\t" + str(args.blacklist))
    print("pseudoreplicates:\t" + str(args.pseudoreplicates))
    print("pseudoreplicates test:\t" + str(args.pseudoreplicates_test))
    print("bins:\t" + str(args.bins))
    print("log trans:\t" + str(args.log_trans))
    print("bin stat:\t" + str(args.bin_stat))
    print("bin size:\t" + str(args.bin_size))
    print("bin trim:\t" + str(args.bin_trim))
    print("bin min px:\t" + str(args.bin_min_pixels))
    print("seed:\t\t" + str(args.seed))
    #print("degree:\t" + str(args.degree))

    print("-----------------------------------------------------------")

    trainer = FlatFieldTrainer(path=input_dir,
                            output_dir=args.output,
                            output_prefix=args.output_prefix,
                            channel=args.channel,
                            nimg=args.nimg,
                            tune=not args.no_tune,
                            merge_n=args.merge_n,
                            fit_darkfield=args.fit_darkfield,
                            all_planes=args.all_planes,
                            max_project=args.max_project,
                            plates=plates,
                            fields=args.fields,
                            threshold=args.threshold,
                            threshold_mode=args.threshold_mode,
                            autosegment=args.autosegment,
                            plot=args.plot,
                            blacklist=args.blacklist,
                            pseudoreplicates=args.pseudoreplicates,
                            pseudoreplicates_test=args.pseudoreplicates_test,
                            nimg_validate=args.nimg_test,
                            bins=args.bins,
                            bin_stat=args.bin_stat,
                            bin_size=args.bin_size,
                            bin_trim=args.bin_trim,
                            bin_min_pixels=args.bin_min_pixels)
    
    # Test mode
    if (args.flatfield is not None):
        trainer.test(args.flatfield)
        sys.exit(0)
    
    # Train modes
    if (args.mode == "BASICPY"):                 
        trainer.train_basicpy()
    elif (args.mode == "POLY"):
        trainer.train_polynomial(use_ridge=args.ridge, degree=args.degree, log_trans=args.log_trans)
    elif (args.mode == "PE"):
        
        if args.pe_index is None:
            log.error("When --mode PE, must provide --pe_index to extract flatfields from")
            sys.exit(1)
        
        trainer.train_pe_index(pe_index=args.pe_index)
    else:
        raise ValueError(f"{args.mode}, not a valid mode")






    
    
    
    