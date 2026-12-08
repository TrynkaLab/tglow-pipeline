#!/usr/bin/env nextflow

include { calculate_scaling_factors } from '../processes/scaling.nf'
include { contentHash } from '../lib/utils.nf'


workflow estimate_scaling_factors {

    take:
        images_ready
        plate_dirs
        sc_autoscale
        sc_manualscale
        sc_scale_slope
        sc_scale_bias
        sc_control_list
        sc_channel_map  // a channel emitting the resolved channel_map path (or a NO_CHANNEL_MAP
                        // sentinel path) - callers are responsible for that resolution, since
                        // finalize_images.nf needs to route through update_channel_map first.
    main:

        // Get scaling string
        if (sc_manualscale != null) {
            scaling_channel = Channel.value(file(sc_manualscale))
        } else {
            scaling_channel = Channel.value(file("NO_SCALE"))
        }

        // Optional slope for the sigmoid curve
        if (sc_scale_slope != null) {
            slope_channel = Channel.value(file(sc_scale_slope))
        } else {
            slope_channel = Channel.value(file("NO_SLOPE"))
        }

        // Optional bias for the sigmoid curve
        if (sc_scale_bias != null) {
            bias_channel = Channel.value(file(sc_scale_bias))
        } else {
            bias_channel = Channel.value(file("NO_BIAS"))
        }

        // scaling_index.tsv (the full per-plate/channel table behind scaling_factors.txt -
        // used by the QC report's Tab 6) only exists on the autoscale path; manual scaling
        // never produces it.
        scaling_index_channel = Channel.value(file("NO_SCALING_INDEX"))

        // Likewise for scaling_warnings.tsv - an empty list means "no warnings panel",
        // which is the right rendering for a run that never derived factors at all.
        scaling_warnings_channel = Channel.value([])

        // sigmoid_inputs.tsv (per control image values behind the sigmoid x1/x2, for Tab 6's
        // density plots) is likewise autoscale-only
        sigmoid_inputs_channel = Channel.value(file("NO_SIGMOID_INPUTS"))

        // Autoscale derives factors (and sigmoid bias/slope) from the measured intensities.
        // sc_channel_map/sc_control_list are both optional - when absent, calculate_scaling_factors
        // (via processes/scaling.nf) falls back to dynamic-range-only scaling from sc_autoscale_q1/q2.
        if (sc_autoscale) {
            calc_out = calculate_scaling_factors(
                images_ready,
                plate_dirs,
                sc_channel_map,
                Channel.value(file(sc_control_list ?: "NO_CONTROLS")),
                contentHash([sc_control_list])
            )

            // No .first() on these: every input to calculate_scaling_factors is a value
            // channel (collect()/Channel.value - see finalize_images.nf's call site), so
            // its outputs are value channels already and .first() only logged "the
            // operator `first` is useless...". If any of those inputs ever becomes a
            // queue channel these need collapsing to a single value again, since they
            // fan out to every per-well rescale task.
            scaling_channel = calc_out.scaling_factors
            scaling_index_channel = calc_out.scaling_index
            scaling_warnings_channel = calc_out.scaling_warnings
            sigmoid_inputs_channel = calc_out.sigmoid_inputs

            // Autoscale fits its own sigmoid bias/slope from the control images - use those
            // unless the user explicitly supplied manual overrides
            if (sc_scale_slope == null && sc_scale_bias == null) {
                slope_channel = calc_out.scaling_slope
                bias_channel = calc_out.scaling_bias
            }
        }
    emit:
        scaling_file=scaling_channel
        slope_file=slope_channel
        bias_file=bias_channel
        scaling_index_file=scaling_index_channel
        scaling_warnings_file=scaling_warnings_channel
        sigmoid_inputs_file=sigmoid_inputs_channel
}
