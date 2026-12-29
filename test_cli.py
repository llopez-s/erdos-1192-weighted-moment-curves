"""Exercise only CLI planning, never the expensive finite calculations."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import call, patch

import check
import check_affine
import check_sections


ROOT = Path(__file__).resolve().parent

# Execute the real entrypoint, stopping before any expensive routine can run.
# This lets a bad field after a good one be tested without doing the good search.
TRACE = """
from pathlib import Path
import runpy
import sys

script = Path(sys.argv[1]).resolve()
blocked = set(sys.argv[2].split(','))
args = sys.argv[3:]
def trace(frame, event, arg):
    if (event == 'call' and frame.f_code.co_filename == str(script)
            and frame.f_code.co_name in blocked):
        raise AssertionError('entered expensive routine: ' + frame.f_code.co_name)
    return trace
sys.argv = [str(script), *args]
sys.settrace(trace)
runpy.run_path(str(script), run_name='__main__')
"""

CHECKERS = [
    ('check.py', 'check_errors,check_permutations,verify_prime',
     [(['--primes', '103', '104'], 'got 104'), (['--primes', '2'], 'got 2')]),
    ('check_affine.py', 'group_and_errors,verify_prime',
     [(['--primes', '103', '104'], 'got 104'), (['--primes', '2'], 'got 2')]),
    ('check_sections.py', 'sieve_checks,orbit_counts,main',
     [(['--primes', '5,6'], 'got 6'), (['--primes', '5,not-an-int'], 'comma-separated')]),
]


def run_guarded(filename, blocked, args):
    return subprocess.run(
        [sys.executable, '-B', '-c', TRACE, str(ROOT / filename), blocked, *args],
        cwd=ROOT, capture_output=True, text=True, timeout=10,
    )


class CliTests(unittest.TestCase):
    def test_bad_field_list_fails_before_any_calculation(self):
        for filename, blocked, cases in CHECKERS:
            for args, message in cases:
                with self.subTest(script=filename, args=args):
                    result = run_guarded(filename, blocked, args)
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertIn('--primes', result.stderr)
                    self.assertIn(message, result.stderr)
                    self.assertEqual(result.stdout, '')

    def test_help_never_enters_calculations(self):
        for filename, blocked, _ in CHECKERS:
            with self.subTest(script=filename):
                result = run_guarded(filename, blocked, ['--help'])
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('--primes', result.stdout)

    def test_cubic_cli_preserves_default_and_explicit_order(self):
        for args, fields, exhaustive in [
            ([], [103, 107, 109, 113], False),
            (['--primes', '109', '103', '109', '--exhaustive'], [109, 103, 109], True),
        ]:
            with self.subTest(args=args), patch.multiple(check, check_errors=lambda: {'errors': True},
                    check_permutations=lambda: {'permutations': 1}), patch.object(
                    check, 'verify_prime', side_effect=lambda p, flag: {'p': p, 'flag': flag}) as verify:
                output = StringIO()
                with redirect_stdout(output):
                    check.cli(args)
                expected = {'exhaustive': exhaustive, 'error_bounds': {'errors': True},
                            'permutations': 1,
                            'fields': [{'p': p, 'flag': exhaustive} for p in fields]}
                self.assertEqual(output.getvalue(), json.dumps(expected, indent=2) + '\n')
                self.assertEqual(verify.call_args_list, [call(p, exhaustive) for p in fields])

    def test_affine_cli_preserves_default_and_explicit_order(self):
        for args, fields, all_shears in [
            ([], [103, 107, 109, 113], False),
            (['--primes', '109', '103', '109', '--all-shears'], [109, 103, 109], True),
        ]:
            with self.subTest(args=args), patch.object(
                    check_affine, 'group_and_errors', return_value={'errors': True}), patch.object(
                    check_affine, 'verify_prime', side_effect=lambda p, flag: {'p': p, 'flag': flag}) as verify:
                output = StringIO()
                with redirect_stdout(output):
                    check_affine.cli(args)
                expected = {'all_shears': all_shears, 'errors': True,
                            'fields': [{'p': p, 'flag': all_shears} for p in fields]}
                self.assertEqual(output.getvalue(), json.dumps(expected, indent=2) + '\n')
                self.assertEqual(verify.call_args_list, [call(p, all_shears) for p in fields])

    def test_sections_cli_preserves_default_and_explicit_order(self):
        sizes = (17, 19, 31, 61, 97, 101, 251, 257, 503, 601, 1009, 1013, 2017, 2027)
        for args, fields in [
            ([], [5, 7, 11, 13]),
            (['--primes', '13, 5,13'], [13, 5, 13]),
        ]:
            with self.subTest(args=args), patch.object(
                    check_sections, 'sieve_checks', return_value={'sieve': 1}), patch.object(
                    check_sections, 'orbit_counts', side_effect=lambda p: {'p': p}) as orbit, patch.object(
                    check_sections, 'main', side_effect=lambda p: {'field': p}) as verify:
                output = StringIO()
                with redirect_stdout(output):
                    check_sections.cli(args)
                expected = {'sieve': {'sieve': 1}, 'larger_orbits': [{'p': p} for p in sizes],
                            'fields': [{'field': p} for p in fields]}
                self.assertEqual(output.getvalue(), json.dumps(expected, indent=2, sort_keys=True) + '\n')
                self.assertEqual(orbit.call_args_list, [call(p) for p in sizes])
                self.assertEqual(verify.call_args_list, [call(p) for p in fields])


if __name__ == '__main__':
    unittest.main()
