#!/usr/bin/env python

"""Aggregate per-well CellProfiler output into per-plate cell-level and image-level parquet files.

Python translation of read_cellprofiler_fileset_b/add_global_ids in
tglow-r/R/io_cellprofiler.r, adapted to run per-plate instead of once over a
whole experiment - CellProfiler's own ImageNumber/ObjectNumber only need to be
unique within one well's output, so this rebuilds a global id per plate from
a short plate index (--plate_id, e.g. "P1") and a well index derived locally
by sorting the plate's well zips alphabetically (both deterministic
regardless of Nextflow's actual, non-deterministic task-completion order).

Each well's CellProfiler output is expected as a self-contained
<plate>_<well>.zip (as written by processes/cellprofiler.nf's `cellprofiler`/
`finalize_and_cellprofiler`), containing one _cell.txt (parent objects), one
_Image.txt (image-level data), optionally _Experiment.txt/_Object
relationships.txt (ignored), and one file per child object type whose rows
are matched to their parent cell via --parent_col and merged onto it.
"""

import argparse
import glob
import logging
import os
import re
import zipfile

import pandas as pd

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

# Smallest number of parent keys a child object must have before "none of them
# matched a cell" is treated as a malformed key rather than a coincidence. A
# child pointing at a cell that is not in _cell.txt is routine, so on a handful
# of rows every key can be an orphan by chance; on thousands it cannot.
MIN_KEYS_FOR_UNMATCHED_CHECK = 10


def find_well_zips(input_dir, plate):
    """Every <plate>_<well>.zip in input_dir, sorted by filename (== sorted by well)."""
    return sorted(glob.glob(os.path.join(input_dir, f"{plate}_*.zip")))


def parse_well_from_zipname(zip_path, plate):
    name = os.path.basename(zip_path)
    prefix = f"{plate}_"
    if not name.startswith(prefix) or not name.endswith(".zip"):
        raise ValueError(f"Zip filename '{name}' does not match the expected '{plate}_<well>.zip' pattern")
    return name[len(prefix):-len(".zip")]


def classify_member(name, child_pattern):
    """Classify a zip member as ('cell'|'image'|'skip', None) or ('child', object_name)."""
    base = os.path.basename(name)
    if base.endswith("_cell.txt"):
        return "cell", None
    if base.endswith("_Image.txt"):
        return "image", None
    if base.endswith("_Experiment.txt"):
        return "skip", None
    if "Object relationships" in base:
        return "skip", None
    match = re.match(child_pattern, base)
    if match:
        return "child", match.group(1)
    return "skip", None


def read_member(zf, name):
    with zf.open(name) as fh:
        try:
            return pd.read_csv(fh, sep="\t")
        except pd.errors.EmptyDataError:
            return pd.DataFrame()


def format_id(v):
    """Format an id value without a trailing '.0' - child id columns become float
    after the left merge in merge_child_object when some cells have no children."""
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v)


def id_key(img, obj):
    """Build a '<ImageNumber>_<ObjectNumber>' join key from two id columns.

    Both sides of the parent/child merge must format ids identically. A bare
    .astype(str) does not: pandas promotes an id column to float64 as soon as it
    holds a single NaN (e.g. a MaskObjects 'Retain' object with no pixels, which
    RelateObjects cannot give a parent), after which every value stringifies as
    '3.0' instead of '3' and the merge silently matches nothing for that well.
    Dropping the NaN rows beforehand does not restore the int dtype, so the
    formatting has to be NaN-proof rather than the column.
    """
    return img.map(format_id) + "_" + obj.map(format_id)


def add_global_ids(df, fileset_id):
    """Add <col>_Global columns for every ImageNumber/ObjectNumber/Object_Number/Parent
    column, mirroring add_global_ids() in tglow-r's io_cellprofiler.r."""
    df = df.copy()

    image_cols = [c for c in df.columns if "ImageNumber" in c]
    for col in image_cols:
        df[f"{col}_Global"] = df[col].map(lambda v: f"{fileset_id}_I{format_id(v)}" if pd.notna(v) else pd.NA)

    if image_cols:
        img_values = df[image_cols[0]]
        object_cols = [c for c in df.columns if ("ObjectNumber" in c) or ("Object_Number" in c) or ("Parent" in c)]
        for col in object_cols:
            df[f"{col}_Global"] = [
                f"{fileset_id}_I{format_id(img)}_O{format_id(obj)}" if pd.notna(img) and pd.notna(obj) else pd.NA
                for img, obj in zip(img_values, df[col])
            ]

    return df


def merge_child_object(cells, cur, obj, parent_col, merge_strategy, zip_path):
    """Aggregate one child object's rows onto `cells` (which already carries a
    "_merge_key" == cell_ImageNumber_cell_ObjectNumber column), returning the
    updated `cells`."""

    if len(cur.columns) == 0:
        log.warning(f"{zip_path}: child object '{obj}' file has no header, skipping (no columns to add)")
        cells[f"{obj}_QC_Object_Count"] = 0
        return cells

    if parent_col not in cur.columns:
        raise ValueError(
            f"Parent col '{parent_col}' not found for child object '{obj}' in {zip_path}. "
            f"Update --parent_col or the CellProfiler pipeline."
        )

    # Unlike R's `cur[[parent.col]] != 0` (which, via R's NA-preserving logical
    # indexing, would keep a row of NA for unassigned/missing children), also
    # drop NaN parent values outright - there's nothing meaningful to merge.
    cur = cur[(cur[parent_col] != 0) & cur[parent_col].notna()].copy()

    if len(cur) == 0:
        log.warning(f"{zip_path}: child object '{obj}' has no rows assigned to a parent, filling NA")
        for col in cur.columns:
            cells[f"{obj}_{col}"] = pd.NA
        cells[f"{obj}_QC_Object_Count"] = 0
        return cells

    cur.columns = [f"{obj}_{c}" for c in cur.columns]
    child_key = id_key(cur[f"{obj}_ImageNumber"], cur[f"{obj}_{parent_col}"])
    child_key.name = "_merge_key"

    # Drop per-child object-identifier columns before aggregating - meaningless
    # once merged onto the parent (matches R's read_cellprofiler_fileset_b exclude.cols).
    exclude_cols = {c for c in cur.columns if "ObjectNumber" in c or "Number_Object_Number" in c}
    agg_cols = [c for c in cur.columns if c not in exclude_cols]
    numeric_cols = [c for c in agg_cols if pd.api.types.is_numeric_dtype(cur[c])]
    categorical_cols = [c for c in agg_cols if c not in numeric_cols]

    grouped = cur.groupby(child_key)
    parts = []
    if numeric_cols:
        parts.append(grouped[numeric_cols].agg(merge_strategy))
    if categorical_cols:
        # Categorical columns aren't averageable - keep the value if every row
        # in the group agrees, otherwise NA (generalizes R, which only ever
        # applied 'mean' and implicitly assumed every column was numeric).
        parts.append(grouped[categorical_cols].agg(lambda s: s.iloc[0] if s.nunique(dropna=False) == 1 else pd.NA))

    agg = pd.concat(parts, axis=1) if parts else pd.DataFrame(index=grouped.size().index)
    agg[f"{obj}_QC_Object_Count"] = grouped.size()
    agg.index.name = "_merge_key"

    # A how="left" merge that matches nothing is indistinguishable downstream
    # from cells that genuinely have no child of this type - both are NA - so it
    # has to be caught here, while both sides of the join are still in scope.
    # Individual unmatched child keys are routine and not checked; every key
    # failing to match means the keys are malformed, not that the data is odd.
    # The float64 id promotion that id_key() guards against produces exactly
    # this, and did so silently for 11 of 20 wells in MUNCHKIN pipeline_v2.
    matched = int(agg.index.isin(cells["_merge_key"]).sum())

    if matched == 0 and len(agg) >= MIN_KEYS_FOR_UNMATCHED_CHECK:
        parent_dtype = cur[f"{obj}_{parent_col}"].dtype
        cell_dtype = cells["cell_ObjectNumber"].dtype
        raise ValueError(
            f"{zip_path}: child object '{obj}' - none of its {len(agg)} parent keys matched a "
            f"cell, so the merge would set every {obj}_* feature to NA for all {len(cells)} "
            f"cells in this well.\n"
            f"  child keys: {agg.index[:3].tolist()}  "
            f"(dtype of {obj}_{parent_col}: {parent_dtype})\n"
            f"  cell keys:  {cells['_merge_key'].head(3).tolist()}  "
            f"(dtype of cell_ObjectNumber: {cell_dtype})\n"
            f"  If those dtypes differ, that is the cause: a float id formats as '3.0' rather "
            f"than '3'. pandas promotes an id column to float as soon as it holds one NaN, and "
            f"dropping the NaN rows does not demote it. See id_key()."
        )

    return cells.merge(agg.reset_index(), how="left", on="_merge_key")


def process_well(zip_path, plate, well, plate_id, parent_col, child_pattern, merge_strategy, skipped=None):
    """Return (cells_df, image_df) for one well, or (None, None) if it has nothing usable.

    A child object whose file has no `parent_col` column (e.g. an accidentally exported
    cell_raw, which the child pattern reads as object 'raw') is skipped with a warning
    rather than failing the plate; (well, obj, member) is appended to `skipped` when given.
    If no child object has the column, --parent_col itself is most likely wrong, so that
    still fails - otherwise every child object's features would be dropped silently.
    """

    fileset_id = f"{plate_id}_{well}"

    with zipfile.ZipFile(zip_path) as zf:
        cell_member = image_member = None
        child_members = {}

        for member in zf.namelist():
            kind, obj = classify_member(member, child_pattern)
            if kind == "cell":
                cell_member = member
            elif kind == "image":
                image_member = member
            elif kind == "child":
                if obj in child_members:
                    log.warning(f"{zip_path}: multiple files matched child object '{obj}', using {member} (overwriting {child_members[obj]})")
                child_members[obj] = member

        if cell_member is None or image_member is None:
            log.warning(f"{zip_path}: missing _cell.txt or _Image.txt, skipping well")
            return None, None

        cells = read_member(zf, cell_member)
        image = read_member(zf, image_member)

        if len(cells) == 0:
            log.warning(f"{zip_path}: _cell.txt has no rows, skipping well")
            return None, None

        cells.columns = [f"cell_{c}" for c in cells.columns]
        cells["_merge_key"] = id_key(cells["cell_ImageNumber"], cells["cell_ObjectNumber"])

        children = {obj: (member, read_member(zf, member)) for obj, member in child_members.items()}

        # Files with no header at all are handled (and warned about) by merge_child_object,
        # so only objects that have columns count towards the parent_col check
        with_header = {obj for obj, (_, cur) in children.items() if len(cur.columns) > 0}
        no_parent = {obj for obj in with_header if parent_col not in children[obj][1].columns}

        if with_header and no_parent == with_header:
            raise ValueError(
                f"{zip_path}: none of the child objects ({', '.join(sorted(with_header))}) have a "
                f"'{parent_col}' column - --parent_col (cpr_parent_col) is probably wrong for this "
                f"CellProfiler pipeline, or the pipeline doesn't relate child objects to cells."
            )

        for obj, (member, cur) in sorted(children.items()):
            if obj in no_parent:
                log.warning(
                    f"{zip_path}: child object '{obj}' (file '{member}') has no '{parent_col}' "
                    f"column - skipping it; its features are not in the parquet. If it shouldn't "
                    f"be exported, remove it from the CellProfiler export, or adjust cpr_child_pattern."
                )
                if skipped is not None:
                    skipped.append((well, obj, member))
                continue
            cells = merge_child_object(cells, cur, obj, parent_col, merge_strategy, zip_path)

    cells = cells.drop(columns=["_merge_key"])

    cells = add_global_ids(cells, fileset_id)
    image = add_global_ids(image, fileset_id)

    for df in (cells, image):
        df["plate"] = plate
        df["well"] = well

    cells["global_cell_id"] = cells.get("cell_ObjectNumber_Global")
    image["global_image_id"] = image.get("ImageNumber_Global")

    return cells, image


def main(args):
    zip_paths = find_well_zips(args.input, args.plate)
    if not zip_paths:
        raise RuntimeError(f"No '{args.plate}_*.zip' files found in {args.input}")

    cells_parts = []
    image_parts = []
    skipped = []

    for well_idx, zip_path in enumerate(zip_paths, start=1):
        well = parse_well_from_zipname(zip_path, args.plate)
        log.info(f"Processing {args.plate} well {well} ({well_idx}/{len(zip_paths)}): {zip_path}")

        cells, image = process_well(
            zip_path, args.plate, well, args.plate_id,
            args.parent_col, args.child_pattern, args.merge_strategy, skipped
        )
        if cells is not None:
            cells_parts.append(cells)
        if image is not None:
            image_parts.append(image)

    # Summarise skipped child objects once, so they aren't lost among the per-well log lines
    if skipped:
        by_obj = {}
        for well, obj, member in skipped:
            by_obj.setdefault((obj, os.path.basename(member)), []).append(well)
        for (obj, member), wells in sorted(by_obj.items()):
            log.warning(
                f"Plate {args.plate}: skipped child object '{obj}' (file '{member}', no "
                f"'{args.parent_col}' column) in {len(wells)}/{len(zip_paths)} well(s): {', '.join(wells)}"
            )

    if not cells_parts:
        log.warning(f"No wells produced any cell rows for plate {args.plate}")

    all_cells = pd.concat(cells_parts, ignore_index=True) if cells_parts else pd.DataFrame()
    all_image = pd.concat(image_parts, ignore_index=True) if image_parts else pd.DataFrame()

    all_cells.to_parquet(args.output_cells, index=False, compression='zstd')
    all_image.to_parquet(args.output_image, index=False, compression='zstd')

    log.info(f"Wrote {args.output_cells} ({len(all_cells)} rows, {len(all_cells.columns)} cols)")
    log.info(f"Wrote {args.output_image} ({len(all_image)} rows, {len(all_image.columns)} cols)")


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Aggregate per-well CellProfiler output into per-plate cell-level and image-level parquet files.")

    parser.add_argument('--input', required=True, help="Directory containing this plate's <plate>_<well>.zip files")
    parser.add_argument('--plate', required=True, help='Plate to process')
    parser.add_argument('--plate_id', required=True, help='Short deterministic plate index (e.g. P1), used to build globally unique cell/image ids')
    parser.add_argument('--merge_strategy', default='mean', choices=['mean', 'median', 'sum'], help='How to aggregate numeric child-object columns onto their parent cell')
    parser.add_argument('--parent_col', default='Parent_cell', help='Column used to match a child object row to its parent cell')
    parser.add_argument('--child_pattern', default=r'^.*_([a-zA-Z]+\d*)\.txt$', help='Regex (first capture group = object name) used to identify a file as a child object and name it')
    parser.add_argument('--output_cells', required=True, help='Output parquet path for the cell-level table')
    parser.add_argument('--output_image', required=True, help='Output parquet path for the image-level table')

    args = parser.parse_args()

    main(args)
