# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Give subtest reports unique JUnit identities before the native producer runs.

No old report or declared counter is repaired/normalized after the fact.
"""
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

_events = []
_enabled = False


@pytest.hookimpl(tryfirst=True)
def pytest_sessionstart(session):
    global _enabled
    _events.clear()
    path = getattr(session.config.option, 'xmlpath', None)
    _enabled = bool(path)
    if path and (Path(path).exists() or Path(path).is_symlink()
                 or Path(path).with_suffix(Path(path).suffix + '.subtests.json').exists()):
        raise pytest.UsageError('JUnit output/ledger must be a new path')


@pytest.hookimpl(wrapper=True, tryfirst=True)
def pytest_runtest_logreport(report):
    original = report.nodeid
    if _enabled and hasattr(report, 'context') and report.when == 'call':
        # The JUnit producer otherwise reuses the parent's node while still
        # incrementing its counters. Outcomes and collection remain unchanged.
        report.nodeid = f'{original} [subtest {len(_events)}: {report.context}]'
        _events.append(dict(parent=original, nodeid=report.nodeid,
                            context=str(report.context), outcome=report.outcome))
    try:
        return (yield)
    finally:
        report.nodeid = original


@pytest.hookimpl(wrapper=True, tryfirst=True)
def pytest_sessionfinish(session, exitstatus):
    result = yield
    path = getattr(session.config.option, 'xmlpath', None)
    if path:
        path = Path(path)
        root = ET.parse(path).getroot()
        for suite in root.iter('testsuite'):
            if int(suite.attrib['tests']) != len(list(suite.iter('testcase'))):
                raise ValueError('JUnit testcase/counter mismatch remains; report is not acceptable')
        ledger = {'schema_version': 1, 'reported_subtests': len(_events),
                  'passed_subtests': sum(e['outcome'] == 'passed' for e in _events),
                  'failed_subtests': sum(e['outcome'] == 'failed' for e in _events),
                  'skipped_subtests': sum(e['outcome'] == 'skipped' for e in _events),
                  'exitstatus': int(exitstatus), 'events': _events}
        with path.with_suffix(path.suffix + '.subtests.json').open('x') as stream:
            json.dump(ledger, stream, indent=2)
    return result
