"""Command-line interface for the installable PASTEL package."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from .runner import list_steps, run_steps


def init_config(output: str | None = None, overwrite: bool = False) -> Path:
    """Copy the bundled config template to the current working directory."""
    if output is None:
        output_path = Path.cwd() / "pastel_config.py"
    else:
        output_path = Path(output).expanduser().resolve()

    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Config already exists: {output_path}\n"
            "Use --overwrite if you want to replace it."
        )

    template = Path(__file__).resolve().parent / "templates" / "config_template.py"
    if not template.exists():
        raise FileNotFoundError(f"Bundled config template not found: {template}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(template, output_path)
    return output_path


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(
        prog="pastel",
        description="PASTEL pixel-resolved SED fitting pipeline."
    )

    parser.add_argument(
        "--list-steps",
        action="store_true",
        help="List available pipeline steps and exit."
    )
    parser.add_argument(
        "--init-config",
        nargs="?",
        const="pastel_config.py",
        help="Write a starter config file. Optional path can be supplied."
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow --init-config to overwrite an existing file."
    )
    parser.add_argument(
        "config",
        nargs="?",
        help="Path to user config .py file."
    )
    parser.add_argument(
        "steps",
        nargs="*",
        help="Step names to run, e.g. cutout prepare_photometry run_sed."
    )

    args = parser.parse_args(argv)

    if args.list_steps:
        list_steps()
        return

    if args.init_config is not None:
        out = init_config(args.init_config, overwrite=args.overwrite)
        print(f"Wrote config template: {out}")
        return

    if args.config is None:
        parser.error(
            "Please provide a config file, or create one with: pastel --init-config pastel_config.py"
        )

    if not args.steps:
        parser.error(
            "Please provide at least one step. Use pastel --list-steps to see options."
        )

    from pathlib import Path
    config_path = Path(args.config).expanduser()
    if not config_path.is_absolute():
        config_path = Path.cwd() / config_path
    config_path = config_path.resolve()
    run_steps(str(config_path), args.steps)


if __name__ == "__main__":
    main()


def init_config_main(argv=None) -> None:
    parser = argparse.ArgumentParser(
        prog="pastel-init",
        description="Write a starter PASTEL config file."
    )
    parser.add_argument(
        "output",
        nargs="?",
        default="pastel_config.py",
        help="Output config path. Default: pastel_config.py"
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing file."
    )
    args = parser.parse_args(argv)
    out = init_config(args.output, overwrite=args.overwrite)
    print(f"Wrote config template: {out}")
