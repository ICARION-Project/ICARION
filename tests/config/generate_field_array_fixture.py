#!/usr/bin/env python3
"""Generate the field-array E2E input in the build tree."""

import importlib.util
import sys
from pathlib import Path


def main():
    generator_path, output_dir = map(Path, sys.argv[1:])
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("example_field_arrays", generator_path)
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    output_dir.mkdir(parents=True, exist_ok=True)
    generator.create_dc_axial_unit(str(output_dir / "dc_axial_unit.h5"))


if __name__ == "__main__":
    main()
