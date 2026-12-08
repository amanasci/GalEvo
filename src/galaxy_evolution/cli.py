import argparse
import json
import os
import shutil
import sys
from pathlib import Path

import yaml

from .io import write_json
from .pipeline import read_config, run_collection
from .preprocess import inspect_fits
from .tng_client import SourceError, TNGClient
from .validate import validate


def main(argv=None):
    parser = argparse.ArgumentParser(description="Construct and inspect IllustrisTNG galaxy histories")
    parser.add_argument("--root", type=Path, default=Path(os.getenv("GALAXY_DATA_ROOT") or "data"))
    commands = parser.add_subparsers(dest="command", required=True)
    for verb in ("inventory", "catalogue", "build"):
        command = commands.add_parser(verb)
        command.add_argument("--config", type=Path, required=True)
        command.add_argument("--fits-mapping", type=Path)
        command.add_argument("--retry-missing", action="store_true")
        command.add_argument("--approve-main", action="store_true")
    command = commands.add_parser("inspect-fits")
    command.add_argument("path", type=Path)
    command = commands.add_parser("validate")
    command.add_argument("--run", required=True)
    command.add_argument("--quick", action="store_true")
    command = commands.add_parser("report")
    command.add_argument("--run", required=True)
    command.add_argument("--previews", action="store_true")
    command = commands.add_parser("calibrate-legacy", help="Build the DR8 profile from cached survey products")
    command.add_argument("--source", type=Path)
    command.add_argument("--psf-calibration", type=Path)
    command.add_argument("--output", type=Path)
    command = commands.add_parser("render", help="Render cached TNG idealized images as Legacy-style JPEGs")
    command.add_argument("--run", required=True)
    command.add_argument("--calibration", type=Path)
    command.add_argument("--seed", type=int, default=20261208)
    command.add_argument("--noise-mode", choices=("independent", "paired"), default="independent")
    command.add_argument("--previews", action="store_true")
    command.add_argument("--preview-snapshot", type=int, default=91)
    command = commands.add_parser("validate-render", help="Check a Legacy render manifest and its files")
    command.add_argument("--manifest", type=Path, required=True)
    args = parser.parse_args(argv)
    root = args.root.resolve()
    try:
        if args.command in {"inventory", "catalogue", "build"}:
            config = read_config(args.config)
            if config["histories"] > 50 and args.command != "inventory" and not args.approve_main:
                parser.error("Main collection requires resource approval and --approve-main")
            root.mkdir(parents=True, exist_ok=True)
            print(f"Free storage: {shutil.disk_usage(root).free / 2**30:.2f} GiB")
            client = TNGClient(interval=config["request_interval_seconds"])
            mapping = yaml.safe_load(args.fits_mapping.read_text()) if args.fits_mapping else {}
            directory = run_collection(root, config, client, args.command, mapping, args.retry_missing)
            print(directory)
        elif args.command == "inspect-fits":
            print(json.dumps(inspect_fits(args.path), indent=2))
        elif args.command == "calibrate-legacy":
            from .legacy_calibration import build_calibration

            source = args.source or root / "phase2" / "sources" / "dr8-1501p020"
            psf = args.psf_calibration or root / "phase2" / "dr8_calibration.npz"
            output = args.output or root / "legacy_calibration" / "pilot"
            result = build_calibration(source, psf, output)
            print(json.dumps({"output": str(output), "calibration_id": result["calibration_id"],
                              "sky_tiles": len(result["tiles"])}, indent=2))
        elif args.command == "render":
            from .legacy_batch import render_catalogue

            manifest = render_catalogue(root, args.run, args.calibration, seed=args.seed, noise_mode=args.noise_mode)
            result = json.loads(manifest.with_name("summary.json").read_text())
            result["manifest"] = str(manifest)
            if args.previews and result["rendered"]:
                from .legacy_preview import make_preview

                preview = manifest.with_name(f"preview-s{args.preview_snapshot}.png")
                make_preview(root, manifest, preview, snapshot=args.preview_snapshot)
                result["preview"] = str(preview)
            print(json.dumps(result, indent=2))
            return int(bool(result["error"]))
        elif args.command == "validate-render":
            from .legacy_batch import validate_render

            result = validate_render(root, args.manifest)
            write_json(args.manifest.with_name("validation.json"), result)
            print(json.dumps(result, indent=2))
            return int(bool(result["errors"]))
        else:
            directory = root / "manifests" / args.run
            if args.command == "report":
                from .report import write_report

                print(json.dumps(write_report(root, directory, args.previews), indent=2))
            else:
                result = validate(root, directory, full=not args.quick)
                write_json(directory / "validation.json", result)
                print(f'Validation found {len(result["errors"])} errors and {len(result["warnings"])} warnings.')
                return int(bool(result["errors"]))
    except SourceError as error:
        print(f"Collection blocked: {error}", file=sys.stderr)
        return 3
    except (FileNotFoundError, ValueError, RuntimeError) as error:
        print(str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
