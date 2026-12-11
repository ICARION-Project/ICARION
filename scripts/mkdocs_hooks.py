# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Derive a public MkDocs tree from the authoritative repository Markdown."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import tempfile
from urllib.parse import unquote

_stage = None


def on_config(config):
    global _stage
    root = Path(config.config_file_path).resolve().parent
    paths = []

    def collect(nav):
        for entry in nav:
            for value in entry.values():
                if isinstance(value, list):
                    collect(value)
                else:
                    paths.append(value)

    collect(config['nav'])
    mapping = {('rtd/index.md' if path == 'index.md' else
                'README.md' if path == 'project.md' else path): path for path in paths}
    _stage = tempfile.TemporaryDirectory(prefix='icarion-manual-')
    stage = Path(_stage.name)
    identities = []
    for source, target in mapping.items():
        original = root / source
        text = original.read_text(encoding='utf-8')

        def link(match):
            value = match.group(1)
            if re.match(r'[A-Za-z][A-Za-z0-9+.-]*:', value) or value.startswith('#'):
                return match.group(0)
            name, marker, anchor = unquote(value).partition('#')
            resource = (original.parent / name).resolve()
            relative = str(resource.relative_to(root))
            destination = mapping.get(relative, relative)
            if not resource.is_file():
                raise ValueError(f'{source}: missing documentation resource {value}')
            if relative not in mapping:
                output = stage / destination
                output.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(resource, output)
            rebased = Path(os.path.relpath(stage / destination, (stage / target).parent)).as_posix()
            return '](' + rebased + ('#' + anchor if marker else '') + ')'

        text = re.sub(r'\]\(([^)]+)\)', link, text)
        output = stage / target
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text, encoding='utf-8')
        identities.append({'source': source, 'render_input': target,
                           'source_sha256': hashlib.sha256(original.read_bytes()).hexdigest(),
                           'render_input_sha256': hashlib.sha256(output.read_bytes()).hexdigest()})
    config['docs_dir'] = str(stage)
    # Audit data is emitted outside the source tree with the generated site.
    output = Path(config['site_dir']).parent / (Path(config['site_dir']).name + '-source-map.json')
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(identities, indent=2) + '\n', encoding='utf-8')
    return config


def on_post_build(config):
    global _stage
    if _stage is not None:
        _stage.cleanup()
        _stage = None
