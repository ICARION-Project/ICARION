# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Bounded gate/report tests; no solver or application transport invocation."""
import hashlib
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'physics'))
import validate_ou_comparison as ou
from ctest_control import prepare_control
from execution_evidence import case_counts
from scoped_collision_report import make_report
from test_suite_evidence import inspect_junit


def test_ou_gate_contracts():
    assert ou.TOLERANCE_PCT == 20.
    assert ou.expected_rejection(1, 'HSD/Langevin relaxation law and production damping are not established')
    assert not ou.expected_rejection(1, 'Cannot open file')
    assert not ou.expected_rejection(124, 'OU requires Friction')
    assert not ou.expected_rejection(-15, 'OU requires Friction')
    assert not ou.expected_rejection(0, 'OU requires Friction')
    rows = [dict(label='Friction+OU', status='PHYSICAL_VALIDATION_PASS')]
    rows += [dict(label=m+'+OU', status='EXPECTED_REJECTION') for m in ou.REJECTION_MODELS]
    assert ou.aggregate_contracts(rows) == 'PASS'
    assert ou.aggregate_contracts(rows[:-1]) == 'INCOMPLETE'
    rows[0]['status'] = 'PHYSICAL_VALIDATION_FAIL'
    assert ou.aggregate_contracts(rows) == 'FAIL'


def test_negative_case_not_physical_pass():
    row = dict(id='rejected', contract='negative', status='EXPECTED_REJECTION', attempted=True,
               executed=False, valid_output=False, analyzed=True, physically_validated=False,
               physical_status='NOT_APPLICABLE', returncode=1)
    result = case_counts([row])
    assert result['expected_rejections'] == 1 and result['physically_validated'] == 0
    assert result['executed'] == 0 and result['failed'] == 0
    assert case_counts([dict(row, returncode=-15)])['failed'] == 1
    for status in ['RUNTIME_FAILURE', 'SKIPPED', 'INCOMPLETE']:
        assert case_counts([dict(row, status=status)])['failed'] == 1


def test_ctest_fresh_control_preserves_build(tmp_path):
    build = tmp_path / 'frozen build'
    build.mkdir()
    (build/'CTestTestfile.cmake').write_text(
        f'add_test(control "{Path(sys.executable).as_posix()}" "-c" "from pathlib import Path; Path(\'owned.log\').write_text(\'ok\')")\n'
        f'set_tests_properties(control PROPERTIES WORKING_DIRECTORY "{build.as_posix()}")\n')
    before = {p.name:p.read_bytes() for p in build.iterdir()}
    new = prepare_control(build, tmp_path/'new logs')
    proc = subprocess.run(['ctest','--test-dir',str(new),'--output-on-failure'],capture_output=True)
    assert proc.returncode == 0, proc.stderr
    assert before == {p.name:p.read_bytes() for p in build.iterdir()}
    assert (new/'owned.log').is_file()
    with pytest.raises(FileExistsError):
        prepare_control(build, new)
    with pytest.raises(ValueError):
        prepare_control(build, build/'bad')


@pytest.mark.parametrize('kind', ['pass', 'fail', 'skip'])
def test_real_junit_subtests(tmp_path, kind):
    test = tmp_path/'test_child.py'
    extra = ('\n    self.fail("must remain failed")' if kind == 'fail' else
             '\n    self.skipTest("must remain skipped")' if kind == 'skip' else '')
    test.write_text('import unittest\nclass Sample(unittest.TestCase):\n'
                    ' def test_subtests(self):\n'
                    '  for i in range(3):\n'
                    '   with self.subTest(i=i):\n'
                    '    self.assertTrue(True)'+extra+'\n')
    report = tmp_path/'junit.xml'
    args = [sys.executable,'-B','-m','pytest','-q','-p','no:cacheprovider','-p','junit_subtests',
            str(test),f'--junitxml={report}']
    run = subprocess.run(args,cwd=tmp_path,env=dict(os.environ,PYTEST_DISABLE_PLUGIN_AUTOLOAD='1', PYTHONPATH=os.pathsep.join([str(HERE), str(HERE.parents[2]), os.environ.get('PYTHONPATH', '')])),capture_output=True)
    root=ET.parse(report).getroot();suite=root.find('testsuite')
    assert int(suite.get('tests')) == len(list(suite.iter('testcase')))
    if kind == 'pass':
        assert run.returncode == 0, run.stderr
        assert inspect_junit(report,0)['executed'] == 4
    else:
        with pytest.raises(ValueError):inspect_junit(report,run.returncode)
    before=report.read_bytes()
    rerun=subprocess.run(args,cwd=tmp_path,env=dict(os.environ,PYTEST_DISABLE_PLUGIN_AUTOLOAD='1', PYTHONPATH=os.pathsep.join([str(HERE), str(HERE.parents[2]), os.environ.get('PYTHONPATH', '')])),capture_output=True)
    assert rerun.returncode != 0 and report.read_bytes() == before


def reference(tmp_path):
    if os.environ.get('ICARION_SCOPED_REFERENCE_MANIFEST'):
        path = Path(os.environ['ICARION_SCOPED_REFERENCE_MANIFEST'])
    else:
        from scoped_report_fixture import make_reference
        path = make_reference(tmp_path)
    return path,hashlib.sha256(path.read_bytes()).hexdigest()


def test_retained_scoped_report_bridge_required(tmp_path):
    p,d=reference(tmp_path);r=make_report(p,d,None)
    assert r['historical_recommended_observables']=='PASS'
    assert r['target_status']=='NOT_ESTABLISHED_SOURCE_BRIDGE_REQUIRED'
    assert r['configurations']['me_4ns_c512']['energy_difference_detected']
    assert r['energy_equivalence']=='NOT_ESTABLISHED'
    assert r['historical_1ns_reference_result']['status']=='FAIL'


def test_scoped_bridge_fixture_and_rejections(tmp_path):
    p,d=reference(tmp_path);ledger=json.loads(p.read_text())
    me=json.loads(Path(ledger['files']['me_summary']['path']).read_text());target='a'*64
    proofs=[]
    for kind in ['numerical_source_review','matched_seed_state_clock']:
        f=tmp_path/(kind+'.json');f.write_text(json.dumps(dict(kind=kind,status='PASS',target_source_digest=target,reference_manifest_sha256=d)))
        proofs.append(dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    b=tmp_path/'synthetic-only-bridge.json'
    record=dict(status='REVIEWED_PASS',reviewer='Synthetic unit-test fixture; NOT actual authorization',
                reviewed_at='test-only',target_source_digest=target,reference_manifest_sha256=d,
                historical_source_identity=me['source_identity'],proofs=proofs)
    b.write_text(json.dumps(record));h=hashlib.sha256(b.read_bytes()).hexdigest()
    r=make_report(p,d,target,b,h)
    assert r['target_status']=='PASS_SCOPED_MEDIAN_ACTIVE_ONLY'
    assert r['energy_equivalence']=='NOT_ESTABLISHED'
    with pytest.raises(ValueError):make_report(p,'0'*64,target,b,h)
    with pytest.raises(ValueError):make_report(p,d,'b'*64,b,h)
    record['status']='PARTIAL';b.write_text(json.dumps(record));h=hashlib.sha256(b.read_bytes()).hexdigest()
    with pytest.raises(ValueError):make_report(p,d,target,b,h)


@pytest.mark.parametrize('field,value', [('status','PARTIAL'),('complete_for_stage',False)])
def test_incomplete_snapshot_rejected(tmp_path,field,value):
    p,d=reference(tmp_path);ledger=json.loads(p.read_text())
    summary=json.loads(Path(ledger['files']['me_summary']['path']).read_text())
    review=json.loads(Path(ledger['files']['me_review']['path']).read_text())
    summary[field]=value
    s=tmp_path/'summary.json';s.write_text(json.dumps(summary));review['summary_sha256']=hashlib.sha256(s.read_bytes()).hexdigest()
    r=tmp_path/'review.json';r.write_text(json.dumps(review))
    for key,path in [('me_summary',s),('me_review',r)]:ledger['files'][key]=dict(path=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    q=tmp_path/'manifest.json';q.write_text(json.dumps(ledger))
    with pytest.raises(ValueError):make_report(q,hashlib.sha256(q.read_bytes()).hexdigest(),None)


def test_unknown_junit_counter_mismatch_rejected(tmp_path):
    f=tmp_path/'bad.xml';f.write_text('<testsuite tests="460" failures="0" errors="0" skipped="0"><testcase name="one"/></testsuite>')
    with pytest.raises(ValueError):inspect_junit(f,0)


def test_ctest_absolute_subdir_rejected(tmp_path):
    build=tmp_path/'build';build.mkdir()
    (build/'CTestTestfile.cmake').write_text('subdirs("/unowned/frozen/build")')
    with pytest.raises(ValueError):prepare_control(build,tmp_path/'new')


def test_explicit_scoped_cli_no_physics_fallback(tmp_path):
    manifest,digest=reference(tmp_path)
    script=HERE.parent/'physics/validate_multi_event_mode.py'
    output=tmp_path/'scoped.json'
    cmd=[sys.executable,'-B',str(script),'--icarion-bin','/must-not-run',
         '--scoped-reference-manifest',str(manifest),'--scoped-reference-sha256',digest,
         '--target-source-digest','a'*64,'--scoped-output',str(output)]
    run=subprocess.run(cmd,capture_output=True)
    assert run.returncode==1
    report=json.loads(output.read_text())
    assert report['target_status']=='NOT_ESTABLISHED_SOURCE_BRIDGE_REQUIRED'
    assert report['historical_1ns_reference_result']['status']=='FAIL'


def test_actual_ctest_receipt_and_control_tamper(tmp_path, monkeypatch):
    import test_suite_evidence as suites
    build = tmp_path / 'immutable build'
    build.mkdir()
    original = f'add_test(one "{Path(sys.executable).as_posix()}" "-c" "pass")\n'
    (build / 'CTestTestfile.cmake').write_text(original)
    monkeypatch.setattr(suites, 'ROOT', tmp_path)
    output = tmp_path / 'new receipt'
    assert suites.run_suite('cpp', build, output, {'run_id': 'synthetic-control'}) == 0
    receipt = output / 'receipt.json'
    assert suites.read_receipt(receipt)['observed']['executed'] == 1
    assert (build / 'CTestTestfile.cmake').read_text() == original
    assert not (build / 'Testing').exists()
    copied = output / 'ctest-control/CTestTestfile.cmake'
    copied.write_text(copied.read_text() + '# altered\n')
    with pytest.raises(ValueError):
        suites.read_receipt(receipt)
