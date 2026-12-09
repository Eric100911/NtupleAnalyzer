"""Load workflow YAML and validate options with the workflow's argument parser."""

import argparse
import json
from pathlib import Path


class ConfigArguments(list):
    def __init__(self, path, options, overrides):
        super().__init__(overrides)
        self.path = path
        self.options = options
        self.resolved = None


def read_config(path, command, overrides):
    import yaml

    document = yaml.safe_load(path.read_text())
    if not isinstance(document, dict) or set(document) - {'workflow', 'options'}:
        raise ValueError('Expected workflow and options in the configuration')
    if document.get('workflow', command) != command:
        raise ValueError(f'Configuration is for {document["workflow"]}, not {command}')
    options = document.get('options', {})
    if not isinstance(options, dict) or not all(isinstance(key, str) for key in options):
        raise ValueError('options must map option names to values')
    return ConfigArguments(path, options, overrides)


def parse_options(parser, argv):
    if not isinstance(argv, ConfigArguments):
        return parser.parse_args(argv)
    options = {option[2:]: action for action in parser._actions
               for option in action.option_strings if option.startswith('--')}
    config_tokens = []
    overrides = {value.split('=', 1)[0] for value in argv if value.startswith('--')}
    for key, value in argv.options.items():
        option = '--' + key
        if key not in options or key == 'help':
            parser.error(f'Unknown configuration option {key!r}')
        if option in overrides:
            continue
        action = options[key]
        if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
            if not isinstance(value, bool):
                parser.error(f'{key} expects a boolean')
            if value == action.const:
                config_tokens.append(option)
        elif isinstance(action, argparse._AppendAction):
            values = value if isinstance(value, list) else [value]
            config_tokens.extend(f'{option}={item}' for item in values)
        elif action.nargs in ('+', '*') or isinstance(action.nargs, int):
            if not isinstance(value, list):
                parser.error(f'{key} expects a list')
            config_tokens.extend([option, *map(str, value)])
        elif isinstance(value, (str, int, float)) and not isinstance(value, bool):
            config_tokens.append(f'{option}={value}')
        else:
            parser.error(f'{key} expects a scalar value')
    resolved = parser.parse_args([*config_tokens, *argv])
    argv.resolved = vars(resolved)
    return resolved


def write_run_manifest(command, arguments):
    if arguments.resolved is None:
        return
    options = arguments.resolved
    if options.get('output_dir'):
        path = Path(options['output_dir']) / 'run_config.json'
    elif options.get('output'):
        output = Path(options['output'])
        path = output.with_name(output.name + '.run_config.json')
    else:
        return
    path.write_text(json.dumps({
        'workflow': command, 'config_path': str(arguments.path.resolve()),
        'working_directory': str(Path.cwd()), 'options': options,
    }, indent=2, default=str) + '\n')

\n