#!/usr/bin/env python

####################################################################
# Script invocation:
# python parse_nd2.py \
#    --input "/path/to/plate_folder" \
#    --output_path "/path/to/output" \
#    --update_name <plate>
####################################################################
# Index a plate of Nikon ND2 well files (one file per well, fields as
# XY points named <well>_<NNNN>) and write the same summary files as
# parse_xml.py does for a PerkinElmer export:
#   manifest.tsv          <well> <row> <col> <plate> <nd2 file>, no header
#   Index.json            PerkinElmer index layout, for parse_fieldmatrix.py
#   acquisition_info.txt  channels, objective, pixel sizes, plate timings
# plus nd2_metadata.json with every file's full metadata, and
# pseudowells.tsv: files whose points don't name a well (e.g. PSF
# stacks) get a pseudowell A01, A02, ... with a warning; this maps each
# to its file (header only when there are none).
#
# Only the metadata is read (no pixel data), so this is quick even for
# a plate of multi-GB files. Fails on any unreadable file (e.g. an
# incomplete copy), a well in two files, or files that disagree on
# channels, image size, planes or pixel size.
####################################################################

import argparse
import logging

from tglow.io.nikon_nd2_parser import NikonND2Parser

logging.basicConfig(format='%(asctime)s %(message)s')
log = logging.getLogger(__name__)
log.setLevel(logging.DEBUG)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Index a folder of Nikon ND2 well files into manifest.tsv, Index.json, nd2_metadata.json, acquisition_info.txt and pseudowells.tsv')
    parser.add_argument('--input', type=str, required=True, help='Folder of ND2 files (one per well), a glob, or a single ND2 file')
    parser.add_argument('--pattern', type=str, default='*.nd2', help='Files to index when --input is a folder (default: *.nd2)')
    parser.add_argument('--output_path', type=str, required=True, help='Output directory')
    parser.add_argument('--update_name', type=str, required=False, default=None, help='Plate name (ND2 files store none; defaults to the folder name)')
    args = parser.parse_args()

    nd2_plate = NikonND2Parser(args.input, args.update_name, pattern=args.pattern)
    nd2_plate.write_manifest(args.output_path)
    nd2_plate.save(args.output_path)
    nd2_plate.save_metadata(args.output_path)
    nd2_plate.write_acquisition_info(args.output_path)
    nd2_plate.write_pseudowells(args.output_path)
