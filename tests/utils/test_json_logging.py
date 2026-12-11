#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
# SPDX-FileCopyrightText: 2026 Christoph Schaefer
"""Bounded JSON sink, content, concurrency and CLI regression checks."""
import argparse
import collections
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--probe', required=True, type=Path)
parser.add_argument('--main', required=True, type=Path)
parser.add_argument('--source', required=True, type=Path)
parser.add_argument('--evidence-dir', type=Path)
args = parser.parse_args()
for name in ('probe', 'main', 'source', 'evidence_dir'):
    value = getattr(args, name)
    if value is not None:
        setattr(args, name, value.resolve())


def strict_records(text):
    def unique_keys(pairs):
        obj = dict(pairs)
        if len(obj) != len(pairs):
            raise ValueError('Duplicate JSON record fields')
        return obj
    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    return [json.loads(line, object_pairs_hook=unique_keys,
                       parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
            for line in lines]


class JsonLoggingTests(unittest.TestCase):
    def setUp(self):
        if args.evidence_dir:
            self.root = args.evidence_dir / self.id().split('.')[-1]
            self.root.mkdir(parents=True, exist_ok=False)
        else:
            self.temp = tempfile.TemporaryDirectory()
            self.addCleanup(self.temp.cleanup)
            self.root = Path(self.temp.name)

    def run_process(self, argv):
        result = subprocess.run([str(x) for x in argv], cwd=args.source,
                                capture_output=True, text=True, encoding="utf-8", timeout=30)
        (self.root / 'argv.json').write_text(json.dumps([str(x) for x in argv], indent=2), encoding='utf-8')
        (self.root / 'stdout.log').write_text(result.stdout, encoding='utf-8')
        (self.root / 'stderr.log').write_text(result.stderr, encoding='utf-8')
        return result

    def probe(self, messages, *, concurrent=False, level='DEBUG', rotation_mb=50, severity=2, category='test'):
        events = [{'cat': category, 'msg': s, 'severity': severity} for s in messages]
        payload = {'events': events, 'concurrent': concurrent, 'level': level, 'rotation_mb': rotation_mb}
        fixture = self.root / 'messages.json'
        fixture.write_text(json.dumps(payload, ensure_ascii=False), encoding='utf-8')
        logfile = self.root / 'records.jsonl'
        result = self.run_process([args.probe, 'json', logfile, fixture])
        self.assertEqual(result.returncode, 0, result.stderr)
        # Logger's existing direct sink announcement is deliberately not a JSON record.
        lines = result.stdout.split('\n')
        self.assertEqual(lines[0], f'Logging to file: {logfile} (max size: {rotation_mb} MB, rotating)')
        console = strict_records('\n'.join(lines[1:]))
        paths = sorted(self.root.glob('records*.jsonl'))
        file_records = [record for path in paths for record in strict_records(path.read_text(encoding='utf-8'))]
        self.assertEqual(collections.Counter(json.dumps(x, sort_keys=True) for x in console),
                         collections.Counter(json.dumps(x, sort_keys=True) for x in file_records))
        for record in console:
            self.assertEqual(set(record), {'time', 'level', 'cat', 'msg'})
            self.assertRegex(record['time'], r'^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}$')
        actual = [r for r in console if r['cat'] == events[0]['cat']] if events else []
        return actual, console

    def roundtrip(self, messages):
        actual, _ = self.probe(messages)
        self.assertEqual([r['msg'] for r in actual], messages)
        self.assertTrue(all(r['level'] == 'info' for r in actual))

    def test_ordinary(self): self.roundtrip(['ordinary message'])
    def test_quotes(self): self.roundtrip(['a "quoted" message'])
    def test_backslashes(self): self.roundtrip([r'C:\Users\Schäfer\file.json', '\\', '\\"'])
    def test_newlines_tabs_cr(self): self.roundtrip(['line1\nline2\tcolumn\rreturn', '\r\n'])
    def test_control_characters(self): self.roundtrip([chr(i) for i in range(32)] + ['\x7f'])
    def test_utf8(self): self.roundtrip(['Schäfer — Ω µ 离子 😀', 'line separator:\u2028paragraph:\u2029'])
    def test_empty(self): self.roundtrip([''])

    def test_category(self):
        category = 'category"\\\nSchäfer'
        actual, _ = self.probe(['message'], category=category)
        self.assertEqual(actual[0]['cat'], category)

    def test_text(self):
        message = 'ordinary "quoted" C:\\path Schäfer'
        fixture = self.root / 'messages.json'
        fixture.write_text(json.dumps({'events': [{'cat': 'text', 'msg': message}]}), encoding='utf-8')
        logfile = self.root / 'text.log'
        result = self.run_process([args.probe, 'text', logfile, fixture])
        self.assertEqual(result.returncode, 0, result.stderr)
        console = result.stdout.splitlines()[1:]
        records = logfile.read_text(encoding='utf-8').splitlines()
        self.assertEqual(console, records)
        self.assertEqual(len(records), 2)
        self.assertRegex(records[1], r'^\[\d{4}-\d{2}-\d{2} [^]]+\] \[text\] \[info\] ')
        self.assertTrue(records[1].endswith(message))

    def test_file_sink_failure(self):
        fixture = self.root / 'messages.json'
        fixture.write_text(json.dumps({'events': [{'cat': 'test', 'msg': 'still on console'}]}), encoding='utf-8')
        result = self.run_process([args.probe, 'json', self.root, fixture])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('Failed to create log file sink:', result.stderr)
        self.assertTrue(any(r['msg'] == 'still on console' for r in strict_records(result.stdout)))

    def test_concurrent(self):
        messages = [f'{i}: "ion"\\path\nµ' for i in range(256)]
        actual, _ = self.probe(messages, concurrent=True)
        self.assertEqual(collections.Counter(r['msg'] for r in actual), collections.Counter(messages))

    def test_filter(self):
        actual, console = self.probe(['filtered debug'], level='INFO', severity=1)
        self.assertEqual(actual, [])
        self.assertEqual(len(console), 1)

    def test_severity(self):
        actual, _ = self.probe(['warning'], severity=3)
        self.assertEqual(actual[0]['level'], 'warning')

    def test_rotation(self):
        messages = [f'{i}:' + '"\\µ' * 10000 for i in range(30)]
        actual, _ = self.probe(messages, rotation_mb=1)
        self.assertEqual(collections.Counter(r['msg'] for r in actual), collections.Counter(messages))
        self.assertGreater(len(list(self.root.glob('records*.jsonl'))), 1)

    def main_run(self, *, quoted_log=False, missing=False):
        # Keep the original legal Linux quote-path reproduction. Native Windows
        # uses legal names with spaces and real backslash-separated temp paths;
        # exact quote/control/UTF-8 message coverage is independent of filenames.
        quoted_name = 'Windows path records.jsonl' if os.name == 'nt' else 'quoted"name.jsonl'
        missing_name = 'missing Windows config.json' if os.name == 'nt' else 'missing"config.json'
        logfile = self.root / (quoted_name if quoted_log else 'records.jsonl')
        config = self.root / missing_name if missing else args.source / 'examples/ims/ims_basic.json'
        if os.name == 'nt':
            self.assertNotIn('"', logfile.name)
            self.assertNotIn('"', config.name)
        command = [args.main, '--log-format', 'json', '--log-file', logfile]
        command += [] if missing else ['--output-dir', self.root, '--set', 'simulation.total_time_s=3e-9']
        result = self.run_process(command + [config])
        self.assertEqual(result.returncode, 1 if missing else 0, result.stderr)
        records = strict_records(logfile.read_text(encoding='utf-8'))
        # Direct stdout may contain arbitrary text. Every logger-produced record begins with {.
        console = strict_records('\n'.join(line for line in result.stdout.splitlines() if line.startswith('{')))
        self.assertEqual(console, records)
        self.assertTrue(any(str(logfile) in r['msg'] for r in records))
        if missing:
            self.assertTrue(any(r['level'] == 'error' and str(config) in r['msg'] for r in records))
        else:
            self.assertTrue(any('Simulation Complete' in r['msg'] for r in records))

    def test_success(self): self.main_run()
    def test_quoted_path_success(self): self.main_run(quoted_log=True)
    def test_failure(self): self.main_run(missing=True)
    def test_quoted_path_failure(self): self.main_run(quoted_log=True, missing=True)

    def test_help_destinations(self):
        result = self.run_process([args.main, '--help'])
        self.assertEqual(result.returncode, 0)
        self.assertIn('console remains enabled', ' '.join(result.stdout.split()))


if __name__ == '__main__':
    unittest.main(argv=[__file__, '-v'])
