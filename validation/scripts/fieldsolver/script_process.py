# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Native launch of Python executable-script validation inputs."""
import os
import sys
from pathlib import Path


def executable_command(argv):
    if os.name == "nt" and argv:
        executable = Path(argv[0])
        if executable.is_file():
            with executable.open("rb") as stream:
                first_line = stream.readline(256)
            if executable.suffix.lower() == ".py" or (
                first_line.startswith(b"#!") and b"python" in first_line.lower()
            ):
                return [sys.executable, *argv]
    return argv
