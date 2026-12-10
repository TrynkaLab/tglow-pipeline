#!/usr/bin/env python

####################################################################
# Split a Nikon ND2 well file into /plate/row/col/<field>.ome.tiff,
# one CZYX OME-TIFF per field, as convert_pe_raw.py does for a
# PerkinElmer export. The well and fields come from the file's XY point
# names (<well>_<NNNN>), or --well for a file without (a pseudowell);
# fields are 1-based. Fields are read one at a
# time, so memory stays at about one field.
####################################################################

import argparse
import logging

from bioio_base.types import PhysicalPixelSizes

import tglow.io.tglow_io as tglow_io

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)


def main(input_file, output_path, plate, well=None):
    # well: for a file that names its well, a guard against the manifest disagreeing; for
    # one that doesn't (e.g. a PSF stack), its pseudowell from parse_nd2.py
    with tglow_io.NikonND2Reader(input_file, plate, well=well) as reader:

        log.info(f"{input_file}: well {reader.well}, {len(reader.fields)} fields, channels {reader.channel_names}")

        z, y, x = reader.pixel_sizes
        writer = tglow_io.AICSImageWriter(output_path,
                                          channel_names=reader.channel_names,
                                          physical_pixel_sizes=PhysicalPixelSizes(z, y, x),
                                          skip_imagestats=True)

        for query in reader.get_queries():
            log.info(f"Processing {query.to_string()}")
            writer.write_stack(reader.read_stack(query), query)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Split a Nikon ND2 well file into /plate/row/col/<field>.ome.tiff')
    parser.add_argument('--input_file', type=str, required=True, help='ND2 file of one well')
    parser.add_argument('--output_path', type=str, required=True, help='Output root, the plate/row/col folders are created in it')
    parser.add_argument('--plate', type=str, required=True, help='Plate name')
    parser.add_argument('-w', '--well', type=str, default=None, help='Well id (e.g. F10). Required for a file whose points name no well (its pseudowell); otherwise fails if the file holds another well')
    args = parser.parse_args()

    main(args.input_file, args.output_path, args.plate, args.well)
