#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Approved D3 reporting over pinned historical evidence; never runs physics."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'fieldsolver'))
from artifact_contract import strict_json
from test_suite_evidence import sha256


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bound(reference, base):
    path = Path(reference['path'])
    if not path.is_absolute():
        path = base / path
    require(sha256(path) == reference['sha256'], f'Evidence identity mismatch: {path}')
    return path


def make_report(manifest_path, expected_sha256, target_source_digest, bridge=None, bridge_sha256=None):
    manifest_path = Path(manifest_path).resolve(strict=True)
    require(sha256(manifest_path) == expected_sha256, 'Reference manifest identity mismatch')
    ledger = strict_json(manifest_path.read_text())
    files = {k: bound(v, manifest_path.parent) for k, v in ledger['files'].items()}
    loaded = {k: strict_json(p.read_text()) for k, p in files.items()}
    se, me, sr, mr = (loaded[k] for k in ('se_summary', 'me_summary', 'se_review', 'me_review'))
    all_seeds = set()
    for summary, review, name in [(se, sr, 'se_summary'), (me, mr, 'me_summary')]:
        require(review['summary_sha256'] == sha256(files[name]), 'Review/snapshot identity mismatch')
        require(summary['status'] == 'PASS' and summary['complete_for_stage'] is True
                and not summary['defects']
                and all(v == 'COMPLETE' for v in summary['calibration_states'].values()),
                'Incomplete or failed historical analysis')
        for g in summary['groups'].values():
            require(g['complete'] is True and g['completed_blocks'] == g['expected_blocks']
                    and all(s == 'COMPLETE' for s in g['states'].values()), 'Incomplete block inventory')
        source = summary['source_identity']
        require(sha256(Path(loaded['settings']['executable'])) == source['executable_sha256'],
                'Historical executable identity mismatch')
        for path, digest in source['inputs'].items():
            require(sha256(Path(path)) == digest, 'Historical source/input identity mismatch')
        for path, digest in source['runner_code'].items():
            require(sha256(Path(path)) == digest, 'Historical analysis source identity mismatch')
        # All retained process receipts/config bytes and actual per-ion seed
        # assignments are mandatory, not just the top-level PASS string.
        successful = {}
        for attempt in summary['attempt_history']:
            require(sha256(Path(attempt['path'])) == attempt['receipt_sha256'], 'Attempt receipt changed')
            receipt = strict_json(Path(attempt['path']).read_text())
            require(receipt['executable_sha256'] == source['executable_sha256'], 'Unbound executable')
            # Failed/cancelled historical attempts stay failed; only a completed
            # successful attempt can back a selected production observation.
            if receipt['returncode'] == 0 and receipt['status'] == 'EXITED':
                successful[attempt['job_id']] = (Path(attempt['path']).parent, receipt)
        for group in summary['groups'].values():
            for observation in group['observations']:
                require(observation['job_id'] in successful, 'Observation lacks successful process')
                directory, process = successful[observation['job_id']]
                require(sha256(directory / 'input.json') == process['input_sha256'], 'Input changed')
                config = strict_json((directory / 'input.json').read_text())
                require(all(i['collision_seed'] == config['simulation']['rng_seed'] + i['ion_id']
                            for i in observation['ions']), 'Actual seed/input mismatch')
                require(strict_json((directory / 'observables.json').read_text()) == observation,
                        'Selected observation differs from retained data')
        seeds = [ion['collision_seed'] for g in summary['groups'].values()
                 for observation in g['observations'] for ion in observation['ions']]
        require(seeds and len(seeds) == len(set(seeds)) and not all_seeds.intersection(seeds),
                'Missing/duplicate or reused actual collision seeds')
        all_seeds.update(seeds)
    require(sr['status'].startswith('PASS') and mr['status'].startswith('PASS'), 'Independent review failed')
    require(se['readiness']['precision_ready'] is True, 'SE reference precision incomplete')
    require(mr['source_identity'] == me['source_identity'], 'Independent source identity mismatch')
    policy = loaded['settings']['studies']['drift']
    reference = me['readiness']['reference_anchor']['id']
    require(reference == 'se_0p0078125ns' and reference in se['groups'], 'Wrong approved fine reference')
    auth = loaded['reference_authorization']
    require(auth['approved'] is True and auth['reviewer']
            and auth['analysis_sha256'] == se['reference_analysis_sha256']
            and auth['review_result_sha256'] == sha256(files['se_review'])
            and auth['reference_evidence_sha256'] == se['evidence_sha256']
            and auth['scientific_sha256'] == se['scientific_sha256'] == me['scientific_sha256'],
            'Reference authorization mismatch')
    ref = se['groups'][reference]['metrics']['median_arrival_s']['estimate']
    require(math.isfinite(ref) and ref > 0, 'Invalid reference median')
    se_status = all(r['inside'] and -r['preserved_margin_s'] <= r['interval_s'][0]
                    <= r['interval_s'][1] <= r['preserved_margin_s'] for r in sr['median_refinements'])
    require(se_status and sr['median_refinements'], 'SE median reference not accepted')
    for r in sr['median_refinements']:
        expected_margin = policy['median_relative_margin'] * se['groups'][r['b']]['metrics']['median_arrival_s']['estimate']
        require(math.isclose(r['preserved_margin_s'], expected_margin, rel_tol=1e-10, abs_tol=1e-20),
                'SE margin differs from bound reference policy')
    rows = {}
    for key, group in me['groups'].items():
        comp = next(c for c in me['comparisons'] if c['a'] == key
                    and c['b'] == 'independent_reference:' + reference)['metrics']
        median = comp['median_arrival_s']['interval']
        margin = policy['median_relative_margin'] * ref
        median_ok = -margin <= median[0] <= median[1] <= margin
        a = group['metrics']['active_fraction']['simultaneous_interval']
        b = se['groups'][reference]['metrics']['active_fraction']['simultaneous_interval']
        active_ok = a[0]-b[1] >= -policy['loss_absolute_margin'] and a[1]-b[0] <= policy['loss_absolute_margin']
        energy = mr['independent_comparisons'][key]['mean_K_eV']
        interval = energy['interval']
        require(all(math.isfinite(x) for x in median + interval + a + b
                    + [energy['difference'], energy['relative_difference']]), 'Nonfinite reported metric')
        reviewed = mr['independent_comparisons'][key]['median_arrival_s']['interval']
        require(all(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-20)
                    for x, y in zip(reviewed, median)), 'Reviewed median interval differs')
        rows[key] = dict(median='PASS' if median_ok else 'NOT_ESTABLISHED',
                         active_fraction='PASS' if active_ok else 'NOT_ESTABLISHED',
                         median_interval_s=median, preserved_margin_s=margin,
                         energy_equivalence='NOT_ESTABLISHED', energy=energy,
                         energy_difference_detected=interval[1] < 0 or interval[0] > 0)
    recommended = policy['recommended_multi_config']
    ready = rows[recommended]['median'] == rows[recommended]['active_fraction'] == 'PASS'
    target_status = 'NOT_ESTABLISHED_SOURCE_BRIDGE_REQUIRED'
    if bridge is not None:
        require(isinstance(target_source_digest, str) and len(target_source_digest) == 64
                and all(c in '0123456789abcdef' for c in target_source_digest), 'Unverifiable target source')
        require(bridge_sha256 and sha256(Path(bridge)) == bridge_sha256, 'Bridge identity mismatch')
        record = strict_json(Path(bridge).read_text())
        require(record['status'] == 'REVIEWED_PASS' and record['reviewer'] and record['reviewed_at']
                and record['target_source_digest'] == target_source_digest
                and record['reference_manifest_sha256'] == expected_sha256
                and record['historical_source_identity'] == me['source_identity'], 'Unreviewed or wrong source bridge')
        require(record['proofs'], 'Missing source-equivalence test receipts')
        kinds = set()
        for proof in record['proofs']:
            p = bound(proof, Path(bridge).parent)
            result = strict_json(p.read_text())
            kinds.add(result['kind'])
            require(result['status'] == 'PASS' and result['target_source_digest'] == target_source_digest
                    and result['reference_manifest_sha256'] == expected_sha256,
                    'Source-equivalence proof failed or unbound')
        require({'numerical_source_review', 'matched_seed_state_clock'} <= kinds,
                'Missing required numerical/RNG-clock equivalence proofs')
        target_status = 'PASS_SCOPED_MEDIAN_ACTIVE_ONLY' if ready else 'NOT_ESTABLISHED'
    return dict(policy='approved-D3-v1', reference_manifest_sha256=expected_sha256,
                reference=reference, historical_SE_median='PASS', configurations=rows,
                recommended=recommended, historical_recommended_observables='PASS' if ready else 'NOT_ESTABLISHED',
                target_source_digest=target_source_digest, target_status=target_status,
                energy_equivalence='NOT_ESTABLISHED', full_physical_equivalence='NOT_ESTABLISHED',
                historical_1ns_reference_result={
                    'path': str(files['historical_1ns']), 'sha256': sha256(files['historical_1ns']),
                    'status': loaded['historical_1ns']['status'],
                    'convergence_status': loaded['historical_1ns']['convergence_gate']['status'],
                    'reference_dt_s': loaded['historical_1ns']['inputs']['convergence_reference_dt']})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', required=True, type=Path)
    p.add_argument('--manifest-sha256', required=True)
    p.add_argument('--target-source-digest', required=True)
    p.add_argument('--bridge', type=Path)
    p.add_argument('--bridge-sha256')
    p.add_argument('--output', required=True, type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('Output exists')
    result = make_report(a.manifest, a.manifest_sha256, a.target_source_digest, a.bridge, a.bridge_sha256)
    with a.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
    return 0 if result['target_status'] == 'PASS_SCOPED_MEDIAN_ACTIVE_ONLY' else 1


if __name__ == '__main__':
    raise SystemExit(main())
