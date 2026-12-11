"""Regenerate joint fit projections from saved fit products."""

import argparse
from pathlib import Path

from ntuple_analyzer.mass_lifetime.views import replot_joint
from scripts.jjp_ctau.config import parse_options


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--caption", default="Work In Progress")
    parser.add_argument("--dpi", type=int, default=120)
    args = parse_options(parser, argv)
    replot_joint(args.input_dir, args.output_dir, caption=args.caption, dpi=args.dpi)


if __name__ == "__main__":
    main()
