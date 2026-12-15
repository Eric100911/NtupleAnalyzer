"""Single public entry point; scientific dependencies remain lazy."""
import argparse
import json
from .config import load_analyses, STAGES
from . import workflow

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    parser.add_argument('--run-dir')
    commands=parser.add_subparsers(dest='command',required=True)
    for name in ('plan','run'):
        child=commands.add_parser(name);child.add_argument('--target',default='validation')
        if name=='run':child.add_argument('--jobs',type=int,default=1)
    child=commands.add_parser('stage');child.add_argument('name',choices=STAGES)
    commands.add_parser('status')
    args=parser.parse_args(argv)
    try:
        configs = load_analyses(args.config, args.run_dir)
        if args.command in ("plan", "status"):
            reports = {}
            for config in configs:
                if args.command == "status":
                    report = workflow.status(config)
                else:
                    items = workflow.graph(config, args.target)
                    workflow.validate_run_location(config, items)
                    report = {"target": args.target, "run_dir": config["run_dir"],
                              "stages": items, "status": workflow.status(config, items)}
                reports[config["_config_path"]] = report
            print(json.dumps(report if len(configs) == 1 else reports, indent=2, default=str))
            return 0
        if args.command == "stage":
            if len(configs) != 1:
                raise ValueError("stage requires one analysis config")
            workflow.execute_stage(args.name, configs[0])
            return 0
        if args.jobs < 1:
            raise ValueError("--jobs must be positive")
        for config in configs:
            code = workflow.run(config, args.target, args.jobs)
            if code:
                return code
        return 0
    except (ValueError,RuntimeError,OSError,KeyError) as error:
        print('ntuple-analyzer: '+str(error),file=__import__('sys').stderr);return 2
