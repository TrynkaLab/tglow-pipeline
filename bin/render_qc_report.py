#!/usr/bin/env python

"""Build the self-contained QC report HTML page (Tab 1 always, tabs 2/5/7 self-gate
on their source columns, tabs 3/4/6 are optional - see subworkflows/qc_report.nf for
which artifacts get passed for which tabs). Thin CLI wrapper - all the actual work is
in tglow.qc.render.build_report.

Nextflow passes disabled optional inputs as placeholder paths (e.g. file("NO_X")),
following the same convention used throughout the rest of the pipeline - a
placeholder simply won't exist on disk, so --resolve_optional treats it as absent.
"""

import argparse
import json
import logging
import os

from tglow.qc.render import build_report
from tglow.qc.warning_log import WarningLog

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

MANUAL_SIGMOID_WARNINGS = "manual_sigmoid_warnings.tsv"


def resolve_optional(path):
    """None or a Nextflow NO_X placeholder (doesn't exist on disk) -> None."""
    if path is None or not os.path.exists(path):
        return None
    return path


def main(args):
    rg_params = json.loads(args.rg_params) if args.rg_params else {}
    ff_params = json.loads(args.ff_params) if args.ff_params else {}
    dc_params = json.loads(args.dc_params) if args.dc_params else {}
    sc_params = json.loads(args.sc_params) if args.sc_params else {}

    # None (not passed at all) renders no warnings panel; an empty list renders the
    # panel saying nothing was raised - see build_scaling_tab's warnings_checked.
    scaling_warnings_paths = [p for p in (args.scaling_warnings or []) if resolve_optional(p)] if args.scaling_warnings else None

    # With sc_autoscale plus manual sc_scale_slope/sc_scale_bias, the images are rescaled with
    # the manual sigmoids, but Tab 6 draws the fitted ones from scaling_index.tsv. Say so in
    # the tab's warnings panel rather than let the curves pass for the ones applied
    if args.manual_sigmoid:
        warnings = WarningLog(source="render_qc_report")
        warnings.warn(
            "Manual sigmoids (sc_scale_slope / sc_scale_bias) were applied to the images. "
            "The sigmoid curves below are the fitted ones from scaling_index.tsv and were not used.",
            category="manual_sigmoid_override",
        )
        warnings.write(MANUAL_SIGMOID_WARNINGS)
        scaling_warnings_paths = (scaling_warnings_paths or []) + [MANUAL_SIGMOID_WARNINGS]

    build_report(
        output_path=args.output,
        measurements_dir=args.measurements_dir,
        manifest_path=args.manifest,
        blacklist_path=resolve_optional(args.blacklist),
        registration_manifest_path=resolve_optional(args.registration_manifest),
        registration_images_dir=resolve_optional(args.registration_images_dir),
        qc_regcor=args.qc_regcor,
        qc_registration_pattern=args.qc_registration_pattern,
        qc_plate_format=args.qc_plate_format,
        qc_n_sample_registration=args.qc_n_sample_registration,
        qc_min_cells_registration=args.qc_min_cells_registration,
        rg_params=rg_params,
        qc_debris_max_pct=args.qc_debris_max_pct,
        qc_debris_min_ratio=args.qc_debris_min_ratio,
        show_flatfield=args.show_flatfield,
        flatfields_dir=resolve_optional(args.flatfields_dir),
        ff_global_flatfield=args.ff_global_flatfield,
        ff_params=ff_params,
        show_decon=args.show_decon,
        decon_samples_dir=resolve_optional(args.decon_samples_dir),
        dc_params=dc_params,
        show_scaling=args.show_scaling,
        scaling_index_path=resolve_optional(args.scaling_index),
        sc_params=sc_params,
        scaling_warnings_paths=scaling_warnings_paths,
        sigmoid_inputs_path=resolve_optional(args.sigmoid_inputs),
        debris_samples_dir=resolve_optional(args.debris_samples_dir),
        well_qc_path=resolve_optional(args.well_qc),
        pipeline_version=args.pipeline_version,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Render the tglow QC report HTML page.")

    parser.add_argument("--measurements_dir", required=True, help="Per-plate dir of measure_intensity parquet output (as staged by stage_as_plate)")
    parser.add_argument("--manifest", required=True, help="rn_manifest.tsv path")
    parser.add_argument("--pipeline_version", default="unknown", help="tglow-pipeline version (workflow.manifest.version), shown in the report footer")
    parser.add_argument("--output", required=True, help="Output HTML path")

    parser.add_argument("--blacklist", default=None, help="rn_blacklist.tsv path, or a NO_X placeholder if not set")
    parser.add_argument("--qc_regcor", type=float, default=0.6)
    parser.add_argument("--qc_registration_pattern", default="registration_corr")
    parser.add_argument("--qc_plate_format", default="auto")
    parser.add_argument("--qc_n_sample_registration", type=int, default=10, help="Registration examples shown per group (worst/best aligning), so 10 gives 20 images")
    parser.add_argument("--qc_min_cells_registration", type=int, default=10, help="Minimum segmented cells for a field to be eligible as a registration example")

    # Tab 7: debris
    parser.add_argument("--qc_debris_max_pct", type=float, default=10.0, help="Max ch<N>__debris_percentage for an image to count as passed")
    parser.add_argument("--qc_debris_min_ratio", type=float, default=1.2, help="Min ch<N>__threshold_mean_ratio for an image to count as passed")
    parser.add_argument("--debris_samples_dir", default=None, help="Output dir of the qc_debris_samples process (highest-debris overlay PNGs), or a NO_X placeholder")

    # Well QC tab, also summarised in Tab 1
    parser.add_argument("--well_qc", default=None, help="well_qc.tsv written by build_well_qc.py")

    # Tab 2: registration
    parser.add_argument("--registration_manifest", default=None, help="rn_manifest_registration.tsv path, or a NO_X placeholder")
    parser.add_argument("--registration_images_dir", default=None, help="Root dir of registration PNGs (rr../registration), or a NO_X placeholder")
    parser.add_argument("--rg_params", default=None, help="JSON dict of rg_* param values, for the Tab 2 settings sidebar")

    # Tab 3: flatfields
    parser.add_argument("--show_flatfield", action="store_true", default=False)
    parser.add_argument("--flatfields_dir", default=None, help="Root dir of flatfield PNGs")
    parser.add_argument("--ff_global_flatfield", action="store_true", default=False)
    parser.add_argument("--ff_params", default=None, help="JSON dict of ff_* param values, for the Tab 3 summary table")

    # Tab 4: decon
    parser.add_argument("--show_decon", action="store_true", default=False)
    parser.add_argument("--decon_samples_dir", default=None, help="Output dir of the qc_decon_samples process (before/after PNGs)")
    parser.add_argument("--dc_params", default=None, help="JSON dict of dc_* param values, for the Tab 4 settings sidebar")

    # Tab 6: scaling factors
    parser.add_argument("--show_scaling", action="store_true", default=False)
    parser.add_argument("--scaling_index", default=None, help="scaling_index.tsv path")
    parser.add_argument("--sc_params", default=None, help="JSON dict of sc_* param values, for the Tab 6 settings sidebar")
    parser.add_argument("--manual_sigmoid", action="store_true", default=False, help="sc_autoscale ran with manual sc_scale_slope/sc_scale_bias: add a Tab 6 warning that the drawn (fitted) sigmoids were not the ones applied")
    parser.add_argument("--sigmoid_inputs", default=None, help="sigmoid_inputs.tsv written by calculate_scaling_factors (per control image values behind the sigmoid x1/x2), drawn as densities behind Tab 6's sigmoid curves, or a NO_X placeholder")
    parser.add_argument("--scaling_warnings", nargs="*", default=None, help="scaling_warnings.tsv file(s) written by calculate_scaling_factors/consensus_scaling_factors, shown as a warnings panel in Tab 6")

    args = parser.parse_args()
    main(args)
