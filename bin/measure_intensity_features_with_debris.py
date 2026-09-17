#!/usr/bin/env python3

"""
TGlow image and cell measurement pipeline.

Outputs (written as object_features/image_features parquet/csv files, one
row per object/image with per-channel stats as ch{N}__{stat} columns, N
0-indexed over the final, cycle-merged channel count - see
channel_indices.tsv/build_object_features_wide et al. below)
-------
object_features
    Cell-level measurements, one row per cell. Per channel:
    ch{N}__mean, ch{N}__median, ch{N}__min, ch{N}__max, ch{N}__q25, ch{N}__q75. Registration
    correlation is reported once per cell (not per channel) as
    ch{ref}_ch{qry}__registration_corr, ref/qry being the 0-indexed
    --ref-nucl-channel/--qry-nucl-channel pair.

image_features
    Image-level measurements, one row per field. Per channel, for the
    default (unfiltered, cell-containing) variant: ch{N}__min, ch{N}__max,
    ch{N}__mean, ch{N}__median, ch{N}__otsu, ch{N}__mce, ch{N}__otsu_log,
    ch{N}__q0..ch{N}__q100. The debris-removed variant of each of those gets
    a "_dbrm" suffix (e.g. ch{N}__mean_dbrm), and the background-only variant
    of each gets a "background_" prefix (e.g. ch{N}__background_mean,
    ch{N}__background_mean_dbrm). Also n_cells_reg_corr_pass (per field, not
    per channel).

    Debris statistics are merged directly into this file (one row per field,
    same key as everything else here) rather than written as a separate
    debris_statistics parquet/csv - see build_debris_statistics_wide. Per
    channel: ch{N}__threshold, ch{N}__mean_intensity,
    ch{N}__threshold_mean_ratio, ch{N}__debris_percentage,
    ch{N}__ori_cell_mask_covered_percent, ch{N}__cell_mask_covered_percent.
    method/cellmask_expansion are plain (non-pivoted) columns, constant for a
    given run.
"""

import argparse
import logging
import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from skimage.filters import threshold_li, threshold_otsu
from skimage.measure import regionprops_table
from skimage.morphology import dilation, disk

from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import gaussian_kde

from tglow.io.image_query import ImageQuery
from tglow.io.tglow_io import AICSImageReader


# Logging
logging.basicConfig(format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
LOGGER.setLevel(logging.DEBUG)

# ============================================================
# Preparation / helper functions
# ============================================================

def configure_indices(value, available_indices, name):
    """
    Configure selected indices from a user-supplied value.

    Parameters
    ----------
    value : str, int, list, or tuple
        "all", a single integer, or a list/tuple of integers.

    available_indices : iterable of int
        Available indices.

    name : str
        Name used in error messages.

    Returns
    -------
    list of int
        Validated and sorted indices.
    """
    available_indices = sorted(int(i) for i in available_indices)

    if value == "all":
        return available_indices

    if isinstance(value, int):
        value = [value]

    elif isinstance(value, str):
        try:
            value = [int(value)]
        except ValueError as exc:
            raise TypeError(f"{name} must be 'all', an integer, or a list of integers.") from exc

    elif not isinstance(value, (list, tuple)):
        raise TypeError(f"{name} must be 'all', an integer, or a list/tuple of integers.")

    value = [int(i) for i in value]

    invalid = sorted(set(value) - set(available_indices))

    if invalid:
        raise IndexError(
            f"{name} contains unavailable indices: {invalid}. Available indices: {available_indices}"
        )

    return sorted(value)


def prepare_image(image):
    """
    Convert a TGlow image stack to CYX format.

    Accepted input:
        (C, Y, X)
        (C, Z, Y, X) where Z == 1

    Returns
    -------
    numpy.ndarray
        Image with shape (C, Y, X).
    """
    image = np.asarray(image)

    if image.ndim == 4:
        if image.shape[1] != 1:
            raise ValueError(f"Expected Z dimension to be 1, got shape {image.shape}")

        image = image[:, 0, :, :]

    elif image.ndim != 3:
        raise ValueError(f"Expected image with 3 or 4 dimensions, got shape {image.shape}")

    return image


def prepare_mask(mask, name):
    """
    Convert a segmentation mask to YX format.
    """
    mask = np.asarray(mask)

    if mask.ndim == 2:
        return mask

    mask = np.squeeze(mask)
    if mask.ndim != 2:
        raise ValueError(f"{name} must be 2D after squeezing. Got shape {mask.shape}")

    return mask


def map_nuclei_to_cells(cell_mask, nucl_mask):
    """
    Map nuclei to cells.

    A nucleus is assigned to a cell if nucleus pixels occur
    within that cell's segmentation mask.

    Returns
    -------
    pandas.DataFrame
        One row per cell containing:

        cell_label
        nucleus_labels
        n_nuclei
    """
    cell_mask = prepare_mask(cell_mask, "cell_mask")
    nucl_mask = prepare_mask(nucl_mask, "nucl_mask")

    if cell_mask.shape != nucl_mask.shape:
        raise ValueError(
            f"Cell mask shape {cell_mask.shape} does not match nucleus mask shape {nucl_mask.shape}"
        )

    cell_labels = np.unique(cell_mask)
    cell_labels = cell_labels[cell_labels != 0]

    results = []

    for cell_label in cell_labels:
        cell_region = cell_mask == cell_label

        nucleus_labels = np.unique(nucl_mask[cell_region])
        nucleus_labels = nucleus_labels[nucleus_labels != 0]

        results.append({"cell_label": int(cell_label), "nucleus_labels": nucleus_labels.tolist(), "n_nuclei": len(nucleus_labels)})

    return pd.DataFrame(results)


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


def parse_display_percentile(value):
    """
    Parse per-channel display percentiles.

    Format
    ------
    channel:percentile,channel:percentile

    Example
    -------
    "0:99.8,3:99.98,5:99.9"
    """
    display_percentile = {}

    for item in value.split(","):
        try:
            channel, percentile = item.split(":")
        except ValueError:
            raise ValueError(f"Invalid display percentile '{item}'. Expected format 'channel:percentile'.")

        channel = int(channel)
        percentile = float(percentile)

        if not 0 < percentile <= 100:
            raise ValueError(
                f"Invalid percentile '{percentile}' for channel {channel}. Percentile must be between 0 and 100."
            )

        display_percentile[channel] = percentile

    return display_percentile


def parse_intensity_mask(value):
    """
    Parse intensity mask specification.

    Example
    -------
    "0:cell,1:nucleus,2:cell"
    -> {0: "cell", 1: "nucleus", 2: "cell"}
    """
    intensity_mask = {}

    for item in value.split(","):
        try:
            channel, mask = item.split(":")
        except ValueError:
            raise ValueError(f"Invalid intensity mask '{item}'. Expected format 'channel:mask'.")

        channel = int(channel)
        mask = mask.lower()

        if mask not in {"cell", "nucleus"}:
            raise ValueError(f"Invalid mask '{mask}' for channel {channel}. Expected 'cell' or 'nucleus'.")

        intensity_mask[channel] = mask

    return intensity_mask


# ============================================================
# Cell-level measurement
# ============================================================

def measure_cell_features(
    image, cell_mask, nucl_mask, channel_list, intensity_mask,
    ref_nucl_channel, qry_nucl_channel
):
    """
    Calculate cell-level measurements.

    Parameters
    ----------
    image : numpy.ndarray
        Image with shape (C, Y, X).

    cell_mask : numpy.ndarray
        Cell segmentation mask.

    nucl_mask : numpy.ndarray
        Nuclear segmentation mask.

    channel_list : list of int
        Channels to measure.

    intensity_mask : dict
        Dictionary specifying whether each channel is measured
        using the cell or nucleus mask.

    ref_nucl_channel : int
        Reference nuclear channel for registration correlation.

    qry_nucl_channel : int
        Query nuclear channel for registration correlation.

    Returns
    -------
    pandas.DataFrame
        One row per cell x channel.
    """
    image = prepare_image(image)
    cell_mask = prepare_mask(cell_mask, "cell_mask")
    nucl_mask = prepare_mask(nucl_mask, "nucl_mask")

    if image.shape[1:] != cell_mask.shape:
        raise ValueError(f"Image shape {image.shape[1:]} does not match cell mask shape {cell_mask.shape}")

    if cell_mask.shape != nucl_mask.shape:
        raise ValueError(f"Cell mask shape {cell_mask.shape} does not match nucleus mask shape {nucl_mask.shape}")

    if ref_nucl_channel >= image.shape[0] or qry_nucl_channel >= image.shape[0]:
        raise IndexError("Registration channels exceed image dimensions.")

    # Cell morphology
    props = regionprops_table(cell_mask, properties=("label", "centroid", "area"))
    morphology = pd.DataFrame(props)
    morphology = morphology.rename(columns={"label": "cell_label", "centroid-0": "centroid_y", "centroid-1": "centroid_x"})

    # Nucleus-to-cell mapping
    nucleus_mapping = map_nuclei_to_cells(cell_mask, nucl_mask)
    morphology = morphology.merge(nucleus_mapping, on="cell_label", how="left")
    morphology["n_nuclei"] = morphology["n_nuclei"].fillna(0).astype(int)

    # Per-cell measurements
    rows = []

    ref_image = image[ref_nucl_channel]
    qry_image = image[qry_nucl_channel]

    for _, cell in morphology.iterrows():

        cell_label = int(cell["cell_label"])
        cell_region = cell_mask == cell_label

        nucleus_region = (nucl_mask > 0) & cell_region

        if np.any(nucleus_region):
            registration_region = nucleus_region
        else:
            registration_region = cell_region

        ref_values = ref_image[registration_region]
        qry_values = qry_image[registration_region]

        valid_registration = np.isfinite(ref_values) & np.isfinite(qry_values)

        ref_values = ref_values[valid_registration]
        qry_values = qry_values[valid_registration]

        if len(ref_values) > 1:
            corr_registration = np.corrcoef(ref_values, qry_values)[0, 1]
        else:
            corr_registration = np.nan

        for channel in channel_list:

            if intensity_mask.get(channel, "cell") == "nucleus":
                measurement_region = nucleus_region

                if not np.any(measurement_region):
                    measurement_region = cell_region
            else:
                measurement_region = cell_region

            values = image[channel][measurement_region]
            values = values[np.isfinite(values) & (values != 0)]

            if values.size == 0:
                intensity_mean = np.nan
                intensity_median = np.nan
                intensity_min = np.nan
                intensity_max = np.nan
                intensity_q25 = np.nan
                intensity_q75 = np.nan
            else:
                intensity_mean = np.mean(values)
                intensity_median = np.median(values)
                intensity_min = np.min(values)
                intensity_max = np.max(values)
                intensity_q25 = np.percentile(values, 25)
                intensity_q75 = np.percentile(values, 75)

            rows.append({
                "cell_label": cell_label,
                "channel": channel,
                "intensity_mean": intensity_mean,
                "intensity_median": intensity_median,
                "intensity_min": intensity_min,
                "intensity_max": intensity_max,
                "intensity_q25": intensity_q25,
                "intensity_q75": intensity_q75,
                "corr_registration": corr_registration
            })

    measurements = pd.DataFrame(rows)

    # Add morphology
    morphology_columns = ["cell_label", "centroid_y", "centroid_x", "area", "n_nuclei"]
    cell_measurement = measurements.merge(morphology[morphology_columns], on="cell_label", how="left")

    return cell_measurement

# ============================================================
# Image-level measurement
# ============================================================

def measure_image_features(image, channel_list):
    """
    Calculate image-level intensity statistics.

    Parameters
    ----------
    image : numpy.ndarray
        Image with shape (C, Y, X).

    channel_list : list of int
        Channels to measure.

    Returns
    -------
    pandas.DataFrame
        One row per channel.
    """
    image = np.asarray(image)

    if image.ndim == 2:
        image = image[np.newaxis, :, :]
    else:
        image = prepare_image(image)

    if max(channel_list) >= image.shape[0]:
        raise IndexError(f"Requested channel exceeds image dimensions: {image.shape}")

    percentiles = [0, 0.1, 1, 5, 25, 50, 75, 95, 99,
                   99.9, 99.99, 99.999, 99.9999, 99.99999, 100]

    rows = []

    for channel in channel_list:
        values = image[channel].ravel()
        values = values[np.isfinite(values) & (values != 0)]

        if values.size == 0:
            LOGGER.warning(f"No valid pixels found for channel {channel}")

            row = {
                "channel": channel,
                "min": np.nan,
                "max": np.nan,
                "mean": np.nan,
                "median": np.nan,
                "otsu": np.nan,
                "mce": np.nan,
                "otsu_log": np.nan
            }

            for percentile in percentiles:
                if percentile not in [0, 100, 0.1, 1, 5, 25, 50, 75, 95,
                                      99, 99.9, 99.99, 99.999, 99.9999, 99.99999]:
                    continue

                if percentile == 0:
                    name = "q0"
                elif percentile == 100:
                    name = "q100"
                else:
                    name = f"q{percentile:g}"

                row[name] = np.nan

            rows.append(row)
            continue

        try:
            otsu_value = threshold_otsu(values, nbins=5000)
        except Exception as exc:
            LOGGER.warning(f"Otsu threshold failed for channel {channel}: {exc}")
            otsu_value = np.nan

        try:
            mce_value = threshold_li(values)
        except Exception as exc:
            LOGGER.warning(f"MCE/Li threshold failed for channel {channel}: {exc}")
            mce_value = np.nan

        try:
            otsu_log_value = calculate_log_otsu(values, value_norm=256)
        except Exception as exc:
            LOGGER.warning(f"Log Otsu failed for channel {channel}: {exc}")
            otsu_log_value = np.nan

        row = {
            "channel": channel,
            "min": np.min(values),
            "max": np.max(values),
            "mean": np.mean(values),
            "median": np.median(values),
            "otsu": otsu_value,
            "mce": mce_value,
            "otsu_log": otsu_log_value
        }

        percentile_values = np.percentile(values, percentiles)

        for percentile, percentile_value in zip(percentiles, percentile_values):
            if percentile == 0:
                name = "q0"
            elif percentile == 100:
                name = "q100"
            else:
                name = f"q{percentile:g}"

            row[name] = percentile_value

        rows.append(row)

    return pd.DataFrame(rows)

def calculate_image_registration_count(
    cell_measurements,
    image_col="plate_well_field",
    cell_col="cell_label",
    registration_col="corr_registration",
    registration_threshold=0.4
):
    """
    Count cells passing the registration correlation threshold
    for each image.

    Parameters
    ----------
    cell_measurements : pandas.DataFrame
        Cell-level measurement dataframe.

    image_col : str
        Column identifying each image/field.

    cell_col : str
        Column identifying individual cells.

    registration_col : str
        Column containing registration correlation values.

    registration_threshold : float
        Minimum correlation required for a cell to pass.

    Returns
    -------
    pandas.DataFrame
        One row per image with the number of cells passing
        the registration correlation threshold.
    """

    required_columns = [image_col, cell_col, registration_col]
    missing_columns = [column for column in required_columns if column not in cell_measurements.columns]

    if missing_columns:
        raise KeyError(f"Missing columns: {missing_columns}")

    measurements = cell_measurements.copy()
    pass_mask = measurements[registration_col].notna() & (measurements[registration_col] > registration_threshold)
    passing_cells = measurements.loc[pass_mask]
    registration_count = passing_cells.groupby(image_col)[cell_col].nunique().reset_index(name="n_cells_reg_corr_pass")
    
    all_images = measurements[[image_col]].drop_duplicates()
    registration_count = all_images.merge(registration_count, on=image_col, how="left")
    registration_count["n_cells_reg_corr_pass"] = registration_count["n_cells_reg_corr_pass"].fillna(0).astype(int)

    return registration_count

# ============================================================
# Debris evaluation
# ============================================================
def calculate_debris_mask(
    image,
    cell_mask,
    channel,
    cellmask_expansion=0,
    method="Otsu_log",
    value_norm=256,
    return_masks=True
):
    """
    Calculate debris mask and debris statistics for one image
    field and channel.

    For each selected image field and channel:

        1. Expand the cell mask if requested.
        2. Define the cell-free region as pixels outside the
           expanded cell mask.
        3. Calculate the selected intensity threshold.
        4. Pixels above the threshold are classified as debris.
        5. Calculate threshold/mean ratio and debris percentage.

    The function does not iterate over fields or channels.
    Iteration is handled by measure_well().

    Parameters
    ----------
    image : np.ndarray
        Image with shape (C, Y, X) or (C, 1, Y, X).

    cell_mask : np.ndarray
        2D labelled cell segmentation mask.

    channel : int
        Single channel index to process.

    cellmask_expansion : int
        Number of pixels used to dilate the cell mask.
        Default = 0.

    method : str
        Thresholding method.

        Supported methods:
            "MCE"
            "Otsu"
            "Otsu_log"
            "Qxx"

        For Qxx methods, xx represents the percentile.
        Examples: "Q95", "Q99.5".

    value_norm : int
        Minimum intensity value used before log transformation
        for the Otsu_log method.
        Default = 256.

    return_masks : bool
        Whether to return intermediate masks.
        Default = True.

    Returns
    -------
    df_debris : pd.DataFrame
        One row containing debris statistics for the selected
        field and channel.

    masks : dict, optional
        Dictionary containing the image and masks used during
        the calculation. Returned only when return_masks=True.

        Keys:
            "image"
            "cell_binary"
            "cell_extended"
            "background_mask"
            "debris_mask"
    """

    # Prepare and validate image and cell mask
    image = prepare_image(image)
    cell_mask = prepare_mask(cell_mask, "cell_mask")

    if image.shape[-2:] != cell_mask.shape:
        raise ValueError(f"Image and cell mask dimensions do not match: {image.shape[-2:]} vs {cell_mask.shape}")

    # Validate channel
    n_channels = image.shape[0]

    if not isinstance(channel, (int, np.integer)):
        raise TypeError("channel must be a single integer.")

    channel = int(channel)

    if channel < 0 or channel >= n_channels:
        raise IndexError(f"Channel {channel} is out of range. Available channels: 0-{n_channels - 1}.")

    # Validate cell mask expansion
    if not isinstance(cellmask_expansion, (int, np.integer)):
        raise TypeError("cellmask_expansion must be an integer.")

    if cellmask_expansion < 0:
        raise ValueError("cellmask_expansion must be >= 0.")

    # Configure and validate thresholding method
    if not isinstance(method, str):
        raise TypeError("method must be a string such as 'MCE', 'Otsu', 'Otsu_log', or 'Q99'.")

    method_clean = method.strip()
    method_upper = method_clean.upper()

    # Expand cell mask
    cell_binary = cell_mask > 0

    if cellmask_expansion > 0:
        cell_extended = dilation(cell_binary, footprint=disk(cellmask_expansion))
    else:
        cell_extended = cell_binary.copy()

    # Define background / cell-free region
    cur_img = image[channel].astype(float)
    background_mask = ~cell_extended

    # Valid image pixels
    #
    # Exclude:
    #   NaN
    #   inf
    #   zero pixels
    #
    # Zero pixels can result from registration.
    valid_image_mask = np.isfinite(cur_img) & (cur_img != 0)

    # Cell-free region containing background + debris
    valid_background_mask = background_mask & valid_image_mask
    values = cur_img[valid_background_mask]

    # Handle no valid background pixels
    if values.size == 0:
        warnings.warn(f"Channel {channel}: no valid non-zero cell-free pixels available.")

        df_debris = pd.DataFrame([{
            "channel": channel,
            "method": method_clean,
            "cellmask_expansion": cellmask_expansion,
            "ori_cell_mask_covered_percent": np.nan,
            "cell_mask_covered_percent": np.nan,
            "threshold": np.nan,
            "mean_intensity": np.nan,
            "threshold_mean_ratio": np.nan,
            "debris_percentage": np.nan
        }])

        debris_mask = np.zeros_like(cur_img, dtype=bool)
        masks = {
            "image": cur_img,
            "cell_binary": cell_binary,
            "cell_extended": cell_extended,
            "background_mask": background_mask,
            "debris_mask": debris_mask
        }

        if return_masks:
            return (df_debris, masks)

        return df_debris

    # Calculate threshold
    threshold_funcs = {
        "OTSU": lambda v: threshold_otsu(v, nbins=5000),
        "OTSU_LOG": lambda v: calculate_log_otsu(v, value_norm=value_norm),
        "MCE": threshold_li,
    }

    if method_upper in threshold_funcs:
        if np.all(values == values[0]):
            threshold = np.nan
        else:
            try:
                threshold = threshold_funcs[method_upper](values)
            except ValueError:
                threshold = np.nan

    elif method_upper.startswith("Q"):
        try:
            percentile = float(method_clean[1:])
        except ValueError:
            raise ValueError(f"Invalid quantile method '{method_clean}'. Use for example Q90, Q95, Q98, Q99, or Q99.5.")
            
        if not 0 <= percentile <= 100:
            raise ValueError(f"Quantile must be between 0 and 100. Got {percentile}.")

        threshold = np.percentile(values, percentile)
    else:
        raise ValueError(f"Unknown threshold method '{method_clean}'. Use MCE, Otsu, Otsu_log, or Qxx.")

    # Calculate cell mask coverage
    #
    # Denominator = whole valid image
    # (finite and non-zero pixels)
    total_valid_pixels = np.sum(valid_image_mask)
    expanded_cell_pixels = cell_extended & valid_image_mask
    cell_pixels = cell_binary & valid_image_mask

    if total_valid_pixels > 0:
        cell_mask_covered_percent = np.sum(expanded_cell_pixels) / total_valid_pixels * 100
        ori_cell_mask_covered_percent = np.sum(cell_pixels) / total_valid_pixels * 100

    else:
        cell_mask_covered_percent = np.nan
        ori_cell_mask_covered_percent = np.nan

    # Calculate mean intensity
    mean_intensity = np.mean(values)

    # Calculate threshold / mean ratio and debris mask
    if not np.isfinite(threshold):
        threshold_mean_ratio = np.nan
        debris_percentage = np.nan

        debris_mask = np.zeros_like(cur_img, dtype=bool)

    else:
        # Threshold / mean ratio
        if mean_intensity == 0:
            threshold_mean_ratio = np.nan
        else:
            threshold_mean_ratio = threshold / mean_intensity

        # Debris mask
        # Debris = valid cell-free pixels above threshold
        debris_mask = valid_background_mask & (cur_img > threshold)

        # Debris percentage
        # Denominator = valid cell-free pixels
        valid_background_pixels = np.sum(valid_background_mask)

        if valid_background_pixels > 0:
            debris_percentage = np.sum(debris_mask) / valid_background_pixels * 100
        else:
            debris_percentage = np.nan

    # Results: debris statistics
    #
    # IMPORTANT:
    # No debris_detected or debris_removal column here.
    df_debris = pd.DataFrame([{
        "channel": channel,
        "method": method_clean,
        "cellmask_expansion": cellmask_expansion,
        "ori_cell_mask_covered_percent": ori_cell_mask_covered_percent,
        "cell_mask_covered_percent": cell_mask_covered_percent,
        "threshold": threshold,
        "mean_intensity": mean_intensity,
        "threshold_mean_ratio": threshold_mean_ratio,
        "debris_percentage": debris_percentage
    }])

    # Masks
    masks = {
        "image": cur_img,
        "cell_binary": cell_binary,
        "cell_extended": cell_extended,
        "background_mask": background_mask,
        "debris_mask": debris_mask
    }

    if return_masks:
        return (df_debris, masks)

    return df_debris

# ============================================================
# Plot functions
# ============================================================
def plot_debris_evaluation(
    image,
    cell_binary,
    cell_extended,
    debris_mask,
    channel,
    cellmask_expansion = 0,
    plate=None,
    well=None,
    field=None,
    method=None,
    display_percentile=99.5,
    display_vmax=None,
    show=False,
    pdf=None,
    figsize=(18, 4)
):
    """
    Plot debris evaluation for one field and one channel.

    The function performs plotting only. The image and all
    masks are assumed to have already been calculated.

    The figure contains:

        1. Original
        2. Expanded cell mask
        3. Cell-free image
        4. Debris mask
        5. Background only

    Parameters
    ----------
    image : np.ndarray
        Single-channel image with shape (Y, X).

    cell_binary : np.ndarray
        Binary cell mask with shape (Y, X).

    cell_extended : np.ndarray
        Expanded binary cell mask with shape (Y, X).

    debris_mask : np.ndarray
        Debris mask for the current channel with shape (Y, X).

    channel : int
        Channel index.

    cellmask_expansion : int
        Cell mask expansion identifier.

    plate : str, optional
        Plate identifier.

    well : str, optional
        Well identifier.

    field : int or str, optional
        Field identifier.

    method : str
        Method identifier.

    display_percentile : float
        Percentile used to determine the display intensity range.

    display_vmax : float, optional
        Maximum intensity for image display. If None, the
        display percentile is used.

    show : bool
        Whether to display the figure.

    pdf : PdfPages, optional
        Open PdfPages object. If provided, the figure is added
        to this PDF.

    figsize : tuple
        Figure size.
    """

    # ========================================================
    # Prepare
    # ========================================================
    image = np.asarray(image, dtype=float)
    cell_binary = np.asarray(cell_binary, dtype=bool)
    cell_extended = np.asarray(cell_extended, dtype=bool)
    debris_mask = np.asarray(debris_mask, dtype=bool)

    # Validate dimensions
    if image.ndim != 2:
        raise ValueError(f"image must be 2D for one channel, got {image.shape}.")

    if cell_binary.shape != image.shape:
        raise ValueError(f"cell_binary dimensions do not match image dimensions: {cell_binary.shape} vs {image.shape}.")

    if cell_extended.shape != image.shape:
        raise ValueError(f"cell_extended dimensions do not match image dimensions: {cell_extended.shape} vs {image.shape}.")

    if debris_mask.shape != image.shape:
        raise ValueError(f"debris_mask dimensions do not match image dimensions: {debris_mask.shape} vs {image.shape}.")

    # ========================================================
    # Display scaling
    # ========================================================

    if display_vmax is not None:
        vmax = float(display_vmax)

    else:
        valid = image[np.isfinite(image) & (image != 0)]
        if valid.size == 0:
            vmax = 1
        else:
            if not 0 < display_percentile <= 100:
                raise ValueError("display_percentile must be between 0 and 100.")
            vmax = np.percentile(valid, display_percentile)
            if vmax <= 0:
                vmax = 1

    # ========================================================
    # Create plotted images
    # ========================================================

    cell_free = np.where(~cell_extended,image,0)
    background_only = np.where(~cell_extended & ~debris_mask, image, 0)

    # ---------------------------------------------------------
    # Create figure
    # ---------------------------------------------------------
    fig, axes = plt.subplots(1,5,figsize=figsize)

    # Original
    im = axes[0].imshow(image, vmin=0, vmax=vmax, cmap="inferno")
    axes[0].set_title(f"Original\nChannel {channel}")
    fig.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04)

    # Expanded cell mask
    axes[1].imshow(cell_extended, cmap="gray", vmin=0, vmax=1)
    axes[1].set_title(f"Cell mask\nexpansion = {cellmask_expansion}")

    # Cell-free image
    im = axes[2].imshow(cell_free, vmin=0, vmax=vmax, cmap="inferno")
    axes[2].set_title("Cell-free")
    fig.colorbar(im, ax=axes[2], fraction=0.046, pad=0.04)

    # Debris mask
    axes[3].imshow(debris_mask, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    axes[3].set_title("Debris mask")

    # Background only
    im = axes[4].imshow(background_only, vmin=0, vmax=vmax, cmap="inferno")
    axes[4].set_title("Background only")
    fig.colorbar(im, ax=axes[4], fraction=0.046, pad=0.04)

    # Format axes and Figure title
    for ax in axes:ax.axis("off")

    title_parts = []

    if plate is not None:
        title_parts.append(f"Plate: {plate}")

    if well is not None:
        title_parts.append(f"Well: {well}")

    if field is not None:
        title_parts.append(f"Field: {field}")

    if method is not None:
        title_parts.append(f"Method: {method}")

    if channel is not None:
        title_parts.append(f"Channel: {channel}")

    title_parts.append(f"Cell mask expansion: {cellmask_expansion}")

    fig.suptitle(" | ".join(title_parts),fontsize=14)

    plt.tight_layout(rect=[0, 0, 1, 0.96])

    # ---------------------------------------------------------
    # Add figure to PDF
    # ---------------------------------------------------------
    if pdf is not None:
        pdf.savefig(fig, bbox_inches="tight")

    # ---------------------------------------------------------
    # Show / close
    # ---------------------------------------------------------
    if show:
        plt.show()
    else:
        plt.close(fig)


# ============================================================
# Wide-format pivot helpers
# ============================================================
#
# calculate_scaling_factors.py and the QC report both expect one row per
# object/image with per-channel stats as ch{N}__{stat} columns (N 0-indexed
# over the final, cycle-merged channel count), rather than the long,
# one-row-per-channel shape the measurement functions above produce. These
# helpers do that pivot so it doesn't need a separate adapter step.
def _pivot_channel_stats(df, meta_cols, stat_cols):
    """Pivot a long (one row per meta group x channel) dataframe to wide.

    Each (meta group, stat) pair becomes a column named ch{channel}__{stat}.
    """
    melted = df.melt(id_vars=meta_cols + ["channel"], value_vars=stat_cols,
                      var_name="stat", value_name="value")
    melted["column_name"] = "ch" + melted["channel"].astype(str) + "__" + melted["stat"]

    wide = melted.pivot_table(index=meta_cols, columns="column_name", values="value", aggfunc="first")
    wide.columns.name = None
    return wide.reset_index()


def build_object_features_wide(cell_measurement, ref_nucl_channel, qry_nucl_channel):
    """Pivot cell_measurement (one row per cell x channel) to one row per cell.

    intensity_mean/median/min/max/q25/q75 are renamed to bare mean/median/min/max/
    q25/q75 so they land on ch{N}__max etc - matching sc_autoscale_q1's default
    ("max") and the same bare stat names image_features uses, rather than
    introducing a distinct ch{N}__intensity_max form calculate_scaling_factors
    wouldn't resolve out of the box.

    corr_registration is measured once per cell (from ref_nucl_channel vs
    qry_nucl_channel - see measure_cell_features), but measure_cell_features
    stamps that same value onto every one of a cell's per-channel rows so it
    survives the melt into cell_measurement. Pivoting it as a per-channel stat
    like the others would produce N identical ch{N}__registration_corr
    columns (one per measured channel, all with the same value) instead of
    the one genuine registration pair - so it's excluded from stat_cols and
    deduplicated back down to one row per cell here instead, reported as a
    single ch{ref}_ch{qry}__registration_corr column (matching
    measure_intensity_features_dummy.py's ch1_ch2__registration_corr
    convention). "registration_corr" (not "corr_registration") keeps the
    substring calculate_scaling_factors.py's filter_registration_correlation/
    sc_registration_pattern (shared with the QC report) match by default.
    """
    meta_cols = ["plate", "row", "col", "well", "field", "plate_well_field",
                 "cell_label", "centroid_x", "centroid_y", "area", "n_nuclei"]
    stat_cols = ["mean", "median", "min", "max", "q25", "q75"]

    df = cell_measurement.rename(columns={
        "intensity_mean": "mean",
        "intensity_median": "median",
        "intensity_min": "min",
        "intensity_max": "max",
        "intensity_q25": "q25",
        "intensity_q75": "q75",
    })

    wide = _pivot_channel_stats(df, meta_cols, stat_cols)

    registration_col = f"ch{ref_nucl_channel}_ch{qry_nucl_channel}__registration_corr"
    registration = (
        df[meta_cols + ["corr_registration"]]
        .drop_duplicates(subset=meta_cols)
        .rename(columns={"corr_registration": registration_col})
    )

    return wide.merge(registration, on=meta_cols, how="left")


def build_image_features_wide(image_measurement):
    """Pivot image_measurement (one row per field x channel x variant) to one row per field.

    Each field x channel has 4 variant rows: image_type in {background, all} x
    debris_removal in {False, True}. The (all, False) variant - unfiltered,
    cell-containing - gets bare stat names (ch{N}__mean, ch{N}__q99, ...), since
    that's the direct measurement a channel_map's dynamic_range_feature/
    plate_offset_feature/sigmoid_lower_feature/sigmoid_upper_feature entry
    should normally reference. The other 3 variants are namespaced: "_dbrm" appended
    when debris_removal=True, "background_" prepended when image_type=="background",
    applied independently so all 4 combinations get distinct column names.
    """
    meta_cols = ["plate", "row", "col", "well", "field", "plate_well_field"]
    exclude = set(meta_cols) | {"channel", "image_type", "debris_removal", "n_cells_reg_corr_pass"}
    stat_cols = [c for c in image_measurement.columns if c not in exclude]

    df = image_measurement.copy()
    prefix = np.where(df["image_type"] == "background", "background_", "")
    suffix = np.where(df["debris_removal"], "_dbrm", "")

    melted = df.melt(id_vars=meta_cols + ["channel"], value_vars=stat_cols,
                      var_name="stat", value_name="value")
    # melt() doesn't carry row-wise extra columns through automatically -
    # repeat prefix/suffix once per stat_col so they line up with melted's rows.
    melted["stat"] = np.tile(prefix, len(stat_cols)) + melted["stat"] + np.tile(suffix, len(stat_cols))
    melted["column_name"] = "ch" + melted["channel"].astype(str) + "__" + melted["stat"]

    wide = melted.pivot_table(index=meta_cols, columns="column_name", values="value", aggfunc="first")
    wide.columns.name = None
    wide = wide.reset_index()

    # n_cells_reg_corr_pass is per-field, not per-channel/variant - every row
    # for a given field already carries the same value (merged in by
    # plate_well_field alone in measure_well), so just take it once.
    reg_count = image_measurement.groupby(meta_cols, as_index=False)["n_cells_reg_corr_pass"].first()
    return wide.merge(reg_count, on=meta_cols, how="left")


def build_debris_statistics_wide(debris_statistics):
    """Pivot debris_statistics (one row per field x channel) to one row per field.

    method/cellmask_expansion are kept as plain (non-pivoted) metadata columns
    since calculate_debris_mask is only ever invoked with the single
    CLI-selected --debris-method/--cellmask-expansion per run, so they're
    constant across every row.
    """
    meta_cols = ["plate", "row", "col", "well", "field", "plate_well_field", "method", "cellmask_expansion"]
    stat_cols = ["ori_cell_mask_covered_percent", "cell_mask_covered_percent",
                 "threshold", "mean_intensity", "threshold_mean_ratio", "debris_percentage"]

    return _pivot_channel_stats(debris_statistics, meta_cols, stat_cols)


# ============================================================
# Measurement per well (main function)
# ============================================================
def measure_well(
    path,
    plate,
    well,
    output_dir,

    # Cell-level measurement
    intensity_mask,
    ref_nucl_channel,
    qry_nucl_channel,
    registration_threshold=0.4,

    # Field/channel selection
    channel="all",
    field="all",

    # Image-level and debris measurement
    cellmask_expansion=0,
    debris_method="Otsu_log",
    value_norm=256,

    # Debris evaluation plot
    plot_debris_evaluation_enabled=False,
    display_percentile=99.5,
    display_vmax=None,

    # General plotting/output
    show_plot=False,
    output_format="parquet"
):
    """
    Measure a single well using cell-level, image-level, and debris measurements.

    Processing is performed field by field within the well.

    For each field:
        1. Load image, cell mask, and nucleus mask.
        2. Measure cell-level features.
        3. Count cells passing registration QC.
        4. Calculate debris masks and debris statistics.
        5. Measure image-level statistics for four image versions:
           background/all × debris retained/excluded.
        6. Optionally generate a debris evaluation plot.

    After all fields are processed:
        7. Combine cell-level measurements.
        8. Combine image-level measurements.
        9. Combine debris statistics.
        10. Generate summary debris and threshold evaluation plots.

    Returns
    -------
    object_features : pd.DataFrame
        Cell-level measurements, pivoted wide (one row per cell, per-channel
        stats as ch{N}__{stat} columns). See build_object_features_wide.

    image_features : pd.DataFrame
        Image-level measurements, pivoted wide (one row per field), with
        debris measurements merged in (see build_debris_statistics_wide). See
        build_image_features_wide for how the 4 background/all x
        debris_removal variants map onto column names.
    """

    # ---------------------------------------------------------
    # IO validation and setup
    # --------------------------------------------------------
    # 1. Parse well and output directory
    # well_id_to_index returns a numeric row id, not the row letter well.relpath
    # (and every other process in the pipeline) expects - go through ImageQuery
    # to get the letter form, matching measure_intensity_features_dummy.py.
    well_iq = ImageQuery.from_plate_well(plate, well)
    row = well_iq.get_row_letter()
    col = int(well_iq.col)

    well_output_dir = os.path.join(output_dir, plate, row, str(col))
    os.makedirs(well_output_dir, exist_ok=True)

    # 2. Read image and masks
    image_reader = AICSImageReader(path, pattern="*.ome.tiff")
    if not image_reader.images:
            warnings.warn(f"No images were found/indexed in: {path}")

    cell_reader = AICSImageReader(path, pattern="*cell_mask*.tiff")
    if not cell_reader.images:
        warnings.warn(f"No cell masks were found/indexed in: {path}")

    nucl_reader = AICSImageReader(path, pattern="*nucl_mask*.tiff")
    if not nucl_reader.images:
        warnings.warn(f"No nucleus masks were found/indexed in: {path}")

    # 3. Configure wells
    if plate not in image_reader.wells:
        raise ValueError(f"Plate '{plate}' was not found in the image reader.")

    if well not in image_reader.wells[plate]:
        raise ValueError(f"Well '{well}' was not found in plate '{plate}'.")

    iq = ImageQuery.from_plate_well(plate, well)
    field_numbers = sorted(int(f) for f in image_reader.get_fields(iq))

    if not field_numbers:
        raise ValueError(f"No image fields found for {plate}/{well}.")

    # 4. Configure fields and channels
    # Configure fields
    field_list = configure_indices(field, field_numbers, "field")

    if not field_list:
        raise ValueError(f"No fields selected for plate {plate}, well {well}.")

    ## Configure channels
    iq.field = str(field_list[0]) #just take any field
    n_channels = len(image_reader.get_img(iq).channel_names)
    channel_list = configure_indices(channel, list(range(n_channels)), "channel")
    if not channel_list:raise ValueError("No channels selected.")

    # 5. Validate registration channels
    if not isinstance(ref_nucl_channel, int):
        raise TypeError("ref_nucl_channel must be an integer.")

    if ref_nucl_channel not in channel_list:
        raise IndexError(f"ref_nucl_channel {ref_nucl_channel} is not available. Available channels: {channel_list}")

    if not isinstance(qry_nucl_channel, int):
        raise TypeError("qry_nucl_channel must be an integer.")

    if qry_nucl_channel not in channel_list:
        raise IndexError(f"qry_nucl_channel {qry_nucl_channel} is not available. Available channels: {channel_list}")

    # 6. Validate intensity_masks and display_percentile
    ## check intensity_masks
    for ch in channel_list:

        if ch not in intensity_mask:
            raise ValueError(f"No intensity mask specified for channel {ch}.")

        if intensity_mask[ch] not in {"cell", "nucleus"}:
            raise ValueError(f"Invalid intensity mask for channel {ch}: {intensity_mask[ch]}. Use 'cell' or 'nucleus'.")

    ## check display_percentile
    display_percentile = parse_display_percentile(display_percentile)

    # ---------------------------------------------------------
    # 7. Process each field
    # ---------------------------------------------------------
    #compile results
    all_cell_measurements = []
    all_image_measurements = []
    all_debris_statistics = []

    #run per field
    for field_number in field_list:

        LOGGER.info("Processing field %s", field_number)
        # 7.1 Read image and masks
        image_query = ImageQuery.from_plate_well(plate,well)
        image_query.field = str(field_number)

        image = image_reader.read_stack(image_query)
        image = prepare_image(image)

        cell_mask = cell_reader.read_stack(image_query)
        nucl_mask = nucl_reader.read_stack(image_query)

        # 7.2 Cell-level measurement
        df_cell_field = measure_cell_features(
            image=image,
            cell_mask=cell_mask,
            nucl_mask=nucl_mask,
            channel_list=channel_list,
            intensity_mask=intensity_mask,
            ref_nucl_channel=ref_nucl_channel,
            qry_nucl_channel=qry_nucl_channel
        )

        df_cell_field["plate"] = plate
        df_cell_field["row"] = row
        df_cell_field["col"] = col
        df_cell_field["well"] = well
        df_cell_field["field"] = field_number

        df_cell_field["plate_well_field"] = df_cell_field["plate"].astype(str) + "_" + df_cell_field["well"].astype(str) + "_" + df_cell_field["field"].astype(str)

        # Re-order so metadata cols come first
        metadata_cols = ["plate", "row", "col", "well", "field","channel", "cell_label","corr_registration", 'centroid_x','centroid_y','area', 'n_nuclei']
        df_cell_field = df_cell_field[metadata_cols + [c for c in df_cell_field.columns if c not in metadata_cols]]

        # 7.3 Calculate number of cells passing registration QC
        registration_count = calculate_image_registration_count(df_cell_field, image_col="plate_well_field", cell_col="cell_label", registration_col="corr_registration", registration_threshold=registration_threshold)
        all_cell_measurements.append(df_cell_field)

        # 7.4 Debris evaluation + image-level measurement
        #compile results
        image_field_measurements = []
        debris_field_statistics = []

        #open pdf for plot later
        if plot_debris_evaluation_enabled:
            pdf_path = os.path.join(well_output_dir, f"{field_number}_debris_evaluation.pdf")
            pdf = PdfPages(pdf_path)
        else: 
            pdf = None


        # run per channel
        for ch in channel_list:

            # Debris analysis
            df_debris_ch, mask_ch = calculate_debris_mask(
                image=image,
                cell_mask=cell_mask,
                channel=ch,
                cellmask_expansion=cellmask_expansion,
                method=debris_method,
                value_norm=value_norm,
                return_masks=True
            )

            debris_mask_ch = mask_ch["debris_mask"]
            cell_binary = mask_ch["cell_binary"]
            cell_extended = mask_ch["cell_extended"]

            # Add debris metadata
            df_debris_ch["plate"] = plate
            df_debris_ch["row"] = row
            df_debris_ch["col"] = col
            df_debris_ch["well"] = well
            df_debris_ch["field"] = field_number
            df_debris_ch["channel"] = ch
            df_debris_ch["method"] = debris_method
            df_debris_ch["cellmask_expansion"] = cellmask_expansion
            df_debris_ch["plate_well_field"] = f"{plate}_{well}_{field_number}"

            metadata_cols = [ "plate", "row", "col", "well", "field", "plate_well_field", "channel", "method", "cellmask_expansion"]

            df_debris_ch = df_debris_ch[metadata_cols + [c for c in df_debris_ch.columns if c not in metadata_cols]]
            debris_field_statistics.append(df_debris_ch)

            # Image versions

            # Background, debris retained
            background_no_debris_removal_ch = np.where(~cell_binary, image[ch], 0)
            df_background_no_removal = measure_image_features(image=background_no_debris_removal_ch, channel_list=[0])
            df_background_no_removal["image_type"] = "background"
            df_background_no_removal["debris_removal"] = False

            # Background, debris excluded
            background_debris_removal_ch = np.where((~cell_extended) & (~debris_mask_ch), image[ch], 0)
            
            df_background_removal = measure_image_features(image=background_debris_removal_ch, channel_list=[0])
            df_background_removal["image_type"] = "background"
            df_background_removal["debris_removal"] = True

            # All, debris retained
            df_all_no_removal = measure_image_features(image=image[ch], channel_list=[0])
            df_all_no_removal["image_type"] = "all"
            df_all_no_removal["debris_removal"] = False

            # All, debris excluded
            cell_expansion_ring = cell_extended & ~cell_binary
            all_debris_removal_ch = np.where(~(cell_expansion_ring | debris_mask_ch), image[ch], 0)
            df_all_removal = measure_image_features(image=all_debris_removal_ch, channel_list=[0])

            df_all_removal["image_type"] = "all"
            df_all_removal["debris_removal"] = True

            # Combine four image-level measurements
            df_image_ch = pd.concat([df_background_no_removal, df_background_removal, df_all_no_removal, df_all_removal], ignore_index=True)

            # The measurement function was run on a single
            # channel image, so restore the original channel.
            df_image_ch["channel"] = ch

            # Add metadata
            df_image_ch["plate"] = plate
            df_image_ch["row"] = row
            df_image_ch["col"] = col
            df_image_ch["well"] = well
            df_image_ch["field"] = field_number
            df_image_ch["plate_well_field"] = df_image_ch["plate"].astype(str) + "_" + df_image_ch["well"].astype(str) + "_" + df_image_ch["field"].astype(str)

            metadata_cols = ["plate", "row", "col", "well", "field", "channel"]
            df_image_ch = df_image_ch[metadata_cols + [c for c in df_image_ch.columns if c not in metadata_cols]]

            image_field_measurements.append(df_image_ch)

            # -----------------------------------------------------
            # Optional debris evaluation plot
            if plot_debris_evaluation_enabled:

                plot_debris_evaluation(
                    image=image[ch],
                    cell_binary=cell_binary,
                    cell_extended=cell_extended,
                    debris_mask=debris_mask_ch,
                    channel=ch,
                    plate=plate,
                    well=well,
                    field=field_number,
                    method=debris_method,
                    cellmask_expansion=cellmask_expansion,
                    display_percentile=display_percentile[ch],
                    display_vmax=display_vmax,
                    show=show_plot,
                    pdf=pdf)

        if pdf is not None:
            pdf.close()
            print(f"Saved debris evaluation PDF to:\n{pdf_path}")

        # 7.5 Add registration count to image measurements
        df_image_field = pd.concat(image_field_measurements, ignore_index=True)
        df_image_field = df_image_field.merge(registration_count[["plate_well_field", "n_cells_reg_corr_pass"]], on="plate_well_field", how="left")

        all_image_measurements.append(df_image_field)
        all_debris_statistics.append(pd.concat(debris_field_statistics, ignore_index=True))

    # 8. Combine all fields
    cell_measurement = pd.concat(all_cell_measurements, ignore_index=True)
    image_measurement = pd.concat(all_image_measurements, ignore_index=True)
    debris_statistics = pd.concat(all_debris_statistics, ignore_index=True)

    # ---------------------------------------------------------
    # 9. Pivot to the wide ch{N}__{stat} shape and save outputs
    # ---------------------------------------------------------
    object_features = build_object_features_wide(cell_measurement, ref_nucl_channel, qry_nucl_channel)
    image_features = build_image_features_wide(image_measurement)

    # Merged in rather than written as its own file - same one-row-per-field key
    # as image_features, and QC/downstream consumers that already load
    # image_features get debris columns for free instead of needing a second load.
    debris_statistics_wide = build_debris_statistics_wide(debris_statistics)
    image_features = image_features.merge(
        debris_statistics_wide,
        on=["plate", "row", "col", "well", "field", "plate_well_field"],
        how="left",
    )

    if output_format == "parquet":
        object_features.to_parquet(os.path.join(well_output_dir, "object_features.parquet"), index=False)
        image_features.to_parquet(os.path.join(well_output_dir, "image_features.parquet"), index=False)

    elif output_format == "csv":
        object_features.to_csv(os.path.join(well_output_dir, "object_features.csv"), index=False)
        image_features.to_csv(os.path.join(well_output_dir, "image_features.csv"), index=False)

    else:
        raise ValueError("output_format must be 'parquet' or 'csv'.")

    return (object_features, image_features)

# ============================================================
# Main
# ============================================================

def main():
    parser = argparse.ArgumentParser(description="Measure TGlow image features for a single well.")

    # Input/output
    parser.add_argument("--path", required=True, help="Path to the image and segmentation data.")
    parser.add_argument("--plate", required=True, help="Plate name.")
    parser.add_argument("--well", required=True, help="Well id, e.g. 'A01'.")
    parser.add_argument("--output-dir", required=True, help="Output directory.")

    # Cell-level measurement
    parser.add_argument("--intensity-mask", required=True, help="Channel measurement masks. Example: 0:cell,1:nucleus,2:cell")
    parser.add_argument("--ref-nucl-channel", type=int, required=True, help="Reference nuclear channel for registration.")
    parser.add_argument("--qry-nucl-channel", type=int, required=True, help="Nuclear channel to compare against the reference.")
    parser.add_argument("--registration-threshold", type=float, default=0.4, help="Registration correlation threshold. Default: 0.4.")

    # Field/channel selection
    parser.add_argument("--channel", default="all", help="Channel to measure, or 'all'.")
    parser.add_argument("--field", default="all", help="Field to measure, or 'all'.")

    # Image-level and debris measurement
    parser.add_argument("--cellmask-expansion", type=int, default=0, help="Cell mask expansion in pixels. Default: 0.")
    parser.add_argument("--debris-method", default="Otsu_log", help="Debris thresholding method. Default: Otsu_log.")
    parser.add_argument("--value-norm", type=int, default=256, help="Value normalisation for Otsu_log. Default: 256.")

    # Plotting
    parser.add_argument("--plot-debris-evaluation-enabled", action="store_true", help="Generate debris evaluation PDFs.")
    parser.add_argument("--display-percentile", required=True, help="Per-channel display percentiles. Format: channel:percentile,channel:percentile. Example: 0:99.8,3:99.98,5:99.9")
    parser.add_argument("--display-vmax", type=float, default=None, help="Fixed maximum intensity for display.")
    parser.add_argument("--show-plot", action="store_true", help="Display plots interactively.")

    # Output
    parser.add_argument("--output-format", default="parquet", choices=["parquet", "csv"], help="Output format. Default: parquet.")

    args = parser.parse_args()
    
    
    # ---------------------------------------------------------
    # Run measurement
    # ---------------------------------------------------------
    measure_well(
        path=args.path,
        plate=args.plate,
        well=args.well,
        output_dir=args.output_dir,

        # Cell-level measurement
        intensity_mask = parse_intensity_mask(args.intensity_mask),
        ref_nucl_channel=args.ref_nucl_channel,
        qry_nucl_channel=args.qry_nucl_channel,
        registration_threshold=args.registration_threshold,

        # Field/channel selection
        channel=args.channel,
        field=args.field,

        # Image-level and debris measurement
        cellmask_expansion=args.cellmask_expansion,
        debris_method=args.debris_method,
        value_norm=args.value_norm,

        # Debris evaluation plot
        plot_debris_evaluation_enabled=args.plot_debris_evaluation_enabled,
        display_percentile=args.display_percentile,
        display_vmax=args.display_vmax,

        # General plotting/output
        show_plot=args.show_plot,
        output_format=args.output_format
    )

if __name__ == "__main__":
    main()
