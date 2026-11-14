"""Compile the cohesin engine into an explicit output directory.

Requires Cython, numpy headers and a C++17 compiler. ``--prebuilt`` instead
installs an existing binary after checking its SHA-256 against
``--expected-sha256`` (for environments without Cython; the binary must have
been built from the same ``cohesin_engine.pyx`` and vendored sources).

    python workflow/scripts/ctcf/simulator/build_engine.py --out-dir results/ctcf/simulator/engine
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as engine_module  # noqa: E402


def compile_engine(out_dir: Path) -> Path:
    import numpy
    from Cython.Build import cythonize
    from setuptools import Extension
    from setuptools.dist import Distribution

    with tempfile.TemporaryDirectory(dir=out_dir) as work:
        extension = Extension(
            "cohesin_engine", [str(HERE / "cohesin_engine.pyx")],
            include_dirs=[numpy.get_include(), str(HERE)], language="c++",
            extra_compile_args=["-O3", "-std=c++17"])
        modules = cythonize([extension], compiler_directives={"language_level": 3},
                            build_dir=work, quiet=True)
        dist = Distribution({"ext_modules": modules})
        command = dist.get_command_obj("build_ext")
        command.build_lib = str(out_dir)
        command.build_temp = str(Path(work) / "temp")
        command.ensure_finalized()
        command.run()
    return engine_module.find_binary(out_dir)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--prebuilt", type=Path, help="existing cohesin_engine*.so to install")
    parser.add_argument("--expected-sha256", help="required with --prebuilt")
    args = parser.parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for old in args.out_dir.glob("cohesin_engine*.so"):
        old.unlink()
    if args.prebuilt:
        if not args.expected_sha256:
            parser.error("--prebuilt requires --expected-sha256")
        digest = engine_module.file_sha256(args.prebuilt)
        if digest != args.expected_sha256:
            raise SystemExit(f"Prebuilt binary checksum {digest} != {args.expected_sha256}")
        binary = args.out_dir / args.prebuilt.name
        shutil.copyfile(args.prebuilt, binary)
        origin = "prebuilt"
    else:
        binary = compile_engine(args.out_dir)
        origin = "compiled"
    record = {"origin": origin, "binary": binary.name, "binary_sha256": engine_module.file_sha256(binary),
              "sources_sha256": {k: engine_module.file_sha256(p) for k, p in engine_module.SOURCES.items()},
              "upstream_revision": (HERE / "vendor/UPSTREAM_REVISION").read_text().strip()}
    (args.out_dir / "engine.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
