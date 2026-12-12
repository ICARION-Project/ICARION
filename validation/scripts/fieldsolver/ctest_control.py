# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Copy CTest control metadata, never executables, into a fresh log owner."""
import json
import re
from pathlib import Path, PurePosixPath

from test_suite_evidence import sha256


def prepare_control(build, destination):
    build, destination = Path(build).resolve(strict=True), Path(destination).resolve()
    if destination == build or destination.is_relative_to(build):
        raise ValueError('CTest control must be outside the immutable build')
    destination.mkdir(parents=True, exist_ok=False)
    records = {}
    names = sorted(build.rglob('CTestTestfile.cmake'))
    if not names or build / 'CTestTestfile.cmake' not in names:
        raise ValueError('Missing CTest control inventory')
    for source in names:
        if source.is_symlink():
            raise ValueError('Symlinked CTest control is unsupported')
        text = source.read_text()
        for subdir in re.findall(r'subdirs\("([^\"]+)"\)', text):
            if Path(subdir).is_absolute() or PurePosixPath(subdir).is_absolute() or '..' in Path(subdir).parts:
                raise ValueError('CTest subdirectories must remain in the copied control tree')
        def working(match):
            path = Path(match[2])
            if path.is_absolute() and path.is_relative_to(build):
                new = destination / path.relative_to(build)
                new.mkdir(parents=True, exist_ok=True)
                return match[1] + new.as_posix() + match[3]
            return match[0]
        copied = re.sub(r'(\bWORKING_DIRECTORY\s+")([^\"]+)(")', working, text)
        target = destination / source.relative_to(build)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(copied)
        records[str(source.relative_to(build))] = {'source_sha256': sha256(source),
                                                 'copied_sha256': sha256(target)}
    with (destination / 'control-identity.json').open('x') as stream:
        json.dump({'build': str(build), 'files': records}, stream, indent=2)
    return destination
