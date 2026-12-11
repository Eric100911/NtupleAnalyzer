"""Command interface for the JJP mass and lifetime analysis."""

import argparse
from importlib import import_module
from pathlib import Path
import sys

from .config import read_config, write_run_manifest

WORKFLOWS = {
    'raw-ctau': ('studies.raw', 'Plot signed decay lengths and mass-window controls'),
    'mass-binned': ('mass.shared_shapes', 'Fit shared mass shapes across cτ bins'),
    'phi-mass-independent': ('mass.independent_shapes', 'Fit independent φ mass shapes'),
    'mass-ctau-check': ('studies.jpsi_mass_ctau', 'Compare leading, subleading and stacked J/ψ'),
    'jpsi-lifetime-comparison': ('lifetime.jpsi_extracted', 'Fit four lifetime models to both J/ψ mass extractions'),
    'phi-bin-merging': ('studies.phi_bin_merging', 'Compare φ cτ binnings'),
    'phi-sidebands': ('studies.phi_sidebands', 'Compare φ sideband decay lengths'),
    'phi-mass-plots': ('plotting.phi_projections', 'Plot shared-shape φ mass projections'),
    'phi-mass-summary': ('plotting.phi_summary', 'Summarize the independent φ mass fits'),
    'lifetime-fit': ('lifetime.fit', 'Fit lifetime PDFs to mass-extracted yields'),
    'phi-lifetime-comparison': ('lifetime.phi_comparison', 'Refit independent φ yields and compare'),
    'phi-tail-trial': ('lifetime.phi_tail_trial', 'Run the empirical φ tail study'),
    'mc-ctau': ('mc.subprocesses', 'Compare six reconstructed MC subprocesses'),
    'mc-phi': ('mc.phi', 'Plot selected φ MC distributions'),
    'mc-jpsi': ('mc.jpsi', 'Plot selected J/ψ MC distributions'),
    'mc-parameters': ('mc.parameter_comparison', 'Compare saved MC lifetime fit parameters'),
    'mc-rebuild': ('mc.rebuild', 'Rebuild GEN-matched selected MC'),
    'mc-truth': ('mc.truth', 'Audit available φ truth information'),
    'mc-ancestry': ('mc.ancestry', 'Compare φ ancestry and lifetime tails'),
    'prefit': ('lifetime.prefit', 'Calibrate lifetime PDFs using explicit controls'),
    'joint-fit': ('joint.fit', 'Fit the 3D, 5D or 6D model'),
    'joint-replot': ('joint.replot', 'Render saved joint-fit projections'),
    'closure': ('validation.closure', 'Run the synthetic calibration and joint-fit closure'),
}


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='\n'.join(f'  {name:25} {helptext}' for name, (_, helptext) in WORKFLOWS.items()),
    )
    parser.add_argument('workflow', choices=WORKFLOWS)
    parser.add_argument('arguments', nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    options = argparse.ArgumentParser(add_help=False)
    options.add_argument('--config', type=Path)
    config, rest = options.parse_known_args(args.arguments)
    arguments = rest
    if config.config:
        try:
            arguments = read_config(config.config, args.workflow, rest)
        except (OSError, ValueError) as error:
            parser.error(str(error))
    module, _ = WORKFLOWS[args.workflow]
    result = import_module(f'scripts.jjp_ctau.{module}').main(arguments)
    if config.config and result in (None, 0):
        write_run_manifest(args.workflow, arguments)
    return result


if __name__ == '__main__':
    sys.exit(main())
