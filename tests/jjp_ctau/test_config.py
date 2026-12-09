import argparse
import unittest

from scripts.jjp_ctau.config import ConfigArguments, parse_options


class ConfigTests(unittest.TestCase):
    def test_yaml_values_are_overridden_by_cli_values(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--input', required=True)
        parser.add_argument('--items', nargs='+', default=[])
        parser.add_argument('--feature', action='store_true')
        args = ConfigArguments(None, {'input': 'from-config.root', 'items': ['a', 'b'],
                                     'feature': True}, ['--input=cli.root', '--items', 'c'])
        parsed = parse_options(parser, args)
        self.assertEqual(parsed.input, 'cli.root')
        self.assertEqual(parsed.items, ['c'])
        self.assertTrue(parsed.feature)
        self.assertEqual(args.resolved['input'], 'cli.root')

    def test_invalid_option_value_reports_parser_error(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--flag', action='store_true')
        args = ConfigArguments(None, {'flag': 'yes'}, [])
        with self.assertRaises(SystemExit):
            parse_options(parser, args)


if __name__ == '__main__':
    unittest.main()

\n