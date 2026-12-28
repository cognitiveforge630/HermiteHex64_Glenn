"""Output locations for Hex64 scripts and the PowerShell launchers."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import sys
import os
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
VARIABLE = "FEM_HEX64_OUTPUT_ROOT"
VARIANTS = ("baseline", "continuous", "spring_z0", "tapered", "redwood_1500")


def load_reader(study, package="mesh"):
    """Keep the mesh reader at its fingerprinted location, separate from output policy."""
    spec = spec_from_file_location(package + "._reader", study / "mesh.py")
    reader = module_from_spec(spec)
    sys.modules[spec.name] = reader
    spec.loader.exec_module(reader)
    return reader


def output_root():
    configured = os.environ.get(VARIABLE)
    if not configured:
        configured = os.environ[VARIABLE] = str(PROJECT / "outputs")
    root = Path(configured)
    if not root.is_absolute():
        raise ValueError(f"{VARIABLE} must be an absolute directory: {configured!r}")
    return root


def results_for(variant, refined=True, *, create=False):
    if variant not in VARIANTS:
        raise ValueError(f"Unknown Hex64 study: {variant!r}")
    path = output_root() / variant / ("yz_refined" if refined else "original")
    if create:
        path.mkdir(parents=True, exist_ok=True)
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=VARIANTS)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    print(results_for(args.study, create=args.create))
