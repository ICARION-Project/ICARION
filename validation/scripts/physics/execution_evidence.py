# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Small process receipts shared by legacy physics drivers, not a suite runner."""

import hashlib
import json
import shutil
import subprocess
import time
from pathlib import Path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_recorded(command, *, cwd, log_path, timeout, env=None):
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    executable = Path(shutil.which(str(command[0])) or str(command[0])).resolve()
    receipt = {"command": list(map(str, command)), "cwd": str(Path(cwd).resolve()),
               "executable": str(executable),
               "executable_sha256": sha256(executable),
               "config_sha256": {str(Path(p).resolve()): sha256(p) for p in command[1:]
                                 if str(p).endswith('.json') and Path(p).is_file()},
               "returncode": None, "status": "STARTED"}
    receipt_path = log_path.with_suffix(log_path.suffix + '.process.json')
    if env and 'ICARION_HDF5_MAX_EMBED_BYTES' in env:
        receipt['environment_overrides'] = {'ICARION_HDF5_MAX_EMBED_BYTES': env['ICARION_HDF5_MAX_EMBED_BYTES']}
    # Provenance must exist before starting a process. Reuse is never implicit.
    with receipt_path.open('x') as handle:
        json.dump(receipt, handle, indent=2)
    started = time.perf_counter()
    try:
        result = subprocess.run(command, cwd=cwd, env=env, capture_output=True, text=True, timeout=timeout)
        code, output = result.returncode, (result.stdout or '') + '\n' + (result.stderr or '')
    except subprocess.TimeoutExpired as exc:
        def decode(value):
            return value.decode(errors='replace') if isinstance(value, bytes) else (value or '')
        code, output = 124, decode(exc.stdout) + '\n' + decode(exc.stderr) + '\nTIMEOUT\n'
    except OSError as exc:
        code, output = 127, str(exc)
    elapsed = time.perf_counter() - started
    log_path.write_text(output)
    receipt.update(returncode=code, elapsed_s=elapsed, status='EXECUTION_PASS' if code == 0 else 'EXECUTION_FAIL')
    receipt_path.write_text(json.dumps(receipt, indent=2))
    return code, elapsed, output


def case_counts(rows):
    if not rows or len({row['id'] for row in rows}) != len(rows):
        raise ValueError('Expected a nonempty unique case inventory')
    keys = ('attempted', 'executed', 'valid_output', 'analyzed', 'physically_validated')
    def failed(row):
        if row.get('contract') == 'negative':
            return not (row.get('attempted') and row.get('analyzed')
                        and row.get('status') == 'EXPECTED_REJECTION'
                        and type(row.get('returncode')) is int and row['returncode'] > 0
                        and row['returncode'] not in (124, 127)
                        and not row.get('valid_output') and not row.get('physically_validated')
                        and not row.get('skipped'))
        return (not all(row.get(k) for k in ('attempted', 'executed', 'valid_output', 'analyzed'))
                or row.get('physical_status') == 'PHYSICAL_VALIDATION_FAIL')
    return dict(expected=len(rows), **{key: sum(bool(r.get(key)) for r in rows) for key in keys},
                missing=sum(not r.get('attempted') for r in rows),
                failed=sum(failed(r) for r in rows),
                expected_rejections=sum(r.get('contract') == 'negative' and not failed(r) for r in rows),
                skipped=sum(bool(r.get('skipped')) for r in rows), cases=rows)


def case_evidence(case_id, log_path, output_path, analyzed, physically_validated=None):
    import h5py

    receipt_path = Path(log_path).with_suffix(Path(log_path).suffix + '.process.json')
    receipt = json.loads(receipt_path.read_text()) if receipt_path.is_file() else {}
    valid = False
    try:
        with h5py.File(output_path, 'r') as handle:
            valid = 'trajectory' in handle or 'analysis' in handle
    except (OSError, ValueError):
        pass
    has_physical_verdict = physically_validated is not None
    physically_validated = bool(physically_validated and valid and analyzed and receipt.get('returncode') == 0)
    return dict(id=case_id, attempted=bool(receipt), executed=receipt.get('returncode') == 0,
                valid_output=valid, analyzed=bool(analyzed), physically_validated=bool(physically_validated),
                physical_status=('PHYSICAL_VALIDATION_PASS' if physically_validated else 'PHYSICAL_VALIDATION_FAIL')
                if has_physical_verdict else 'PHYSICAL_VALIDATION_NOT_ESTABLISHED')


def negative_case_evidence(case_id, log_path, output_path, diagnostic_matches):
    receipt_path = Path(log_path).with_suffix(Path(log_path).suffix + '.process.json')
    receipt = json.loads(receipt_path.read_text()) if receipt_path.is_file() else {}
    code = receipt.get('returncode')
    ok = bool(receipt and type(code) is int and code > 0 and code not in (124, 127)
              and diagnostic_matches
              and not Path(output_path).exists())
    return dict(id=case_id, contract='negative', attempted=bool(receipt), executed=code == 0,
                valid_output=Path(output_path).exists(), analyzed=bool(diagnostic_matches),
                physically_validated=False, physical_status='NOT_APPLICABLE', returncode=code,
                status='EXPECTED_REJECTION' if ok else 'RUNTIME_FAILURE')
