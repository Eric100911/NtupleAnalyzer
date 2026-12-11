#!/usr/bin/env python3
"""Fit the stored J/ψ shared and independent mass-extracted lifetime spectra."""
import argparse
import json
from pathlib import Path
from ntuple_analyzer.mass_lifetime.lifetime import fit_jpsi_extracted
from scripts.jjp_ctau.lifetime.fit import clean
from scripts.jjp_ctau.config import parse_options

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parse_options(parser, argv)
    payload = fit_jpsi_extracted(args.input_dir)
    with args.output.open('x') as stream:
        json.dump(clean(payload), stream, indent=2, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
