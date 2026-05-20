"""
PASTEL v1.00 package runner.

This package keeps the notebook workflow but separates each notebook cell
into a Python step file. Steps are executed in one shared namespace so the
behavior stays close to the original notebook.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

# =========================================================
# Package paths
# =========================================================
PACKAGE_DIR = Path(__file__).resolve().parent
PACKAGE_ROOT = PACKAGE_DIR
RESOURCE_DIR = PACKAGE_DIR / "resources"
STEP_DIR = PACKAGE_DIR / "steps"


# =========================================================
# Available individual steps
# =========================================================
STEP_ORDER = [
    "setup",
    "emline_filters",
    "cutout",
    "make_kernels",
    "psf_convolution",
    "rgb",
    "pixel_selection",
    "prepare_cigale",
    "prepare_bagpipe",
    "run_cigale",
    "run_bagpipe",
    "sed_output",
    "emline_output",
    "plot_emline",
]


# =========================================================
# High-level commands
# =========================================================
PREPARE_PHOTOMETRY_STEPS = [
    "cutout",
    "make_kernels",
    "psf_convolution",
    "rgb",
    "pixel_selection",
    "prepare_cigale",
    "prepare_bagpipe",
]

RUN_SED_ALL_STEPS = [
    "run_cigale",
    "sed_output",
    "emline_filters",
    "emline_output",
    "plot_emline",
]


# =========================================================
# Internal helpers
# =========================================================
def _exec_file(path: Path, namespace: dict) -> None:
    """
    Execute one Python file inside the shared PASTEL namespace.
    """
    code = path.read_text(encoding="utf-8")
    namespace["__file__"] = str(path)
    exec(compile(code, str(path), "exec"), namespace)


def _load_config(config_path: str | os.PathLike) -> dict:
    """
    Load user config file.

    Relative paths are resolved relative to the current working directory,
    not relative to the PASTEL package folder.
    """
    config_path = Path(config_path).expanduser()

    if not config_path.is_absolute():
        config_path = Path.cwd() / config_path

    config_path = config_path.resolve()

    if not config_path.exists():
        raise FileNotFoundError(f"Config file not found: {config_path}")

    ns = {
        "__file__": str(config_path),
        "__name__": "__pastel_config__",
    }

    with open(config_path, "r") as f:
        code = compile(f.read(), str(config_path), "exec")
        exec(code, ns)

    return ns


def make_namespace(config_path: str | os.PathLike) -> dict:
    """
    Create a fresh PASTEL namespace:
        1. execute common imports
        2. execute user config
        3. execute black-box setup

    The config is loaded before changing the current directory to the
    package folder. This is important so relative config paths are resolved
    from where the user runs the command.
    """
    ns = {
        "__name__": "__pastel_runner__",
        "PASTEL_PACKAGE_ROOT": str(PACKAGE_ROOT),
        "PASTEL_RESOURCE_DIR": str(RESOURCE_DIR),
    }

    # Load config before changing cwd.
    config_ns = _load_config(config_path)

    old_cwd = os.getcwd()
    os.chdir(str(PACKAGE_ROOT))

    try:
        _exec_file(PACKAGE_DIR / "common_imports.py", ns)
        ns.update(config_ns)
        _exec_file(STEP_DIR / "setup.py", ns)

    finally:
        os.chdir(old_cwd)

    return ns


def expand_steps(steps: list[str]) -> list[str]:
    """
    Expand high-level commands into individual PASTEL steps.
    """
    expanded = []

    for step in steps:
        if step == "prepare_photometry":
            expanded.extend(PREPARE_PHOTOMETRY_STEPS)

        elif step == "run_sed_all":
            expanded.extend(RUN_SED_ALL_STEPS)

        else:
            expanded.append(step)

    return expanded


def run_steps(config_path: str | os.PathLike, steps: list[str]) -> dict:
    """
    Run one or more steps in a shared namespace.
    """
    expanded = expand_steps(steps)

    available_groups = [
        "prepare_photometry",
        "run_sed_all",
    ]

    unknown = [s for s in expanded if s not in STEP_ORDER]
    if len(unknown) > 0:
        raise ValueError(
            f"Unknown step(s): {unknown}. "
            f"Available individual steps: {STEP_ORDER}. "
            f"Available high-level commands: {available_groups}."
        )

    ns = make_namespace(config_path)

    old_cwd = os.getcwd()
    os.chdir(str(PACKAGE_ROOT))

    try:
        for step in expanded:
            print("\n" + "=" * 80)
            print(f"PASTEL step: {step}")
            print("=" * 80)

            step_file = STEP_DIR / f"{step}.py"

            if not step_file.exists():
                raise FileNotFoundError(f"Step file not found: {step_file}")

            _exec_file(step_file, ns)

    finally:
        os.chdir(old_cwd)

    return ns


def list_steps() -> None:
    """
    Print available individual steps and high-level commands.
    """
    print("Available PASTEL steps:")
    for s in STEP_ORDER:
        print("  -", s)

    print("\nHigh-level commands:")
    print(
        "  - prepare_photometry  "
        "# cutout -> make_kernels -> psf_convolution -> rgb -> "
        "pixel_selection -> prepare_cigale -> prepare_bagpipe"
    )
    print(
        "  - run_sed_all         "
        "# run_cigale -> sed_output -> emline_filters -> emline_output -> plot_emline"
    )

    print("\nNote:")
    print("  BAGPIPE is not included in run_sed_all.")
    print("  Run BAGPIPE separately with:")
    print("      pastel pastel_config.py run_bagpipe")


def main(argv=None) -> None:
    """
    Command-line entry point.
    """
    parser = argparse.ArgumentParser(
        description="Run PASTEL v1.00 package steps."
    )

    parser.add_argument(
        "config",
        nargs="?",
        help="Path to user config .py"
    )

    parser.add_argument(
        "steps",
        nargs="*",
        help=(
            "Step names to run, e.g. cutout, prepare_photometry, "
            "run_sed_all, run_bagpipe, or sed_output"
        )
    )

    parser.add_argument(
        "--list-steps",
        action="store_true",
        help="List available steps and exit"
    )

    args = parser.parse_args(argv)

    if args.list_steps:
        list_steps()
        return

    if args.config is None:
        parser.error(
            "Please provide a config file, e.g. "
            "pastel pastel_config.py cutout"
        )

    if not args.steps:
        parser.error(
            "Please provide at least one step, e.g. "
            "cutout, prepare_photometry, run_sed_all"
        )

    run_steps(args.config, args.steps)


if __name__ == "__main__":
    main()
