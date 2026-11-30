#!/usr/bin/env python3

"""PhytoOno: An open-source GC-EI-MS analysis pipeline."""

from pathlib import Path
import argparse
import json
import subprocess
import sys
import time

VERSION = "0.1.0"
BASE = Path(__file__).resolve().parent
SCRIPTS = BASE / "scripts"

parser = argparse.ArgumentParser(
    description="PhytoOno GC-EI-MS analysis pipeline"
)

parser.add_argument("--config", type=Path, required=True)
parser.add_argument("--version", action="version",
                    version=f"PhytoOno {VERSION}")

args = parser.parse_args()

config_path = args.config.resolve()

with config_path.open(encoding="utf-8") as handle:
    config = json.load(handle)

def resolve_path(value):
    return (config_path.parent / value).resolve()

raw = resolve_path(config["raw_directory"])
library = resolve_path(config["library"])
out = resolve_path(config["output_directory"])

title = config.get("project_name", "GC/MS Research Results")

if not raw.is_dir():
    raise NotADirectoryError(raw)

if not list(raw.glob("*.raw")):
    raise FileNotFoundError(f"No .raw entries in {raw}")

if not library.is_file():
    raise FileNotFoundError(library)

metadata_args = []

if config.get("metadata"):
    metadata = resolve_path(config["metadata"])
    if not metadata.is_file():
        raise FileNotFoundError(metadata)
    metadata_args = ["--metadata", str(metadata)]

mz_args = []

if config.get("mz_range"):
    limits = config["mz_range"]
    if len(limits) != 2 or limits[0] >= limits[1]:
        raise ValueError("Invalid mz_range")
    mz_args = ["--mz-range", *map(str, limits)]

# Prevent accidental overwriting of existing analyses.
if out.exists() and any(out.iterdir()):
    raise FileExistsError(
        f"Output directory is not empty: {out}"
    )

out.mkdir(parents=True, exist_ok=True)

steps = [
    (
        "Raw data validation",
        "check_raw_data.py",
        [
            "--raw-dir", str(raw),
            "--out", str(out / "tics")
        ]
    ),
    (
        "MoNA spectral screening",
        "run_mona_screen.py",
        [
            "--raw-dir", str(raw),
            "--library", str(library),
            "--out", str(out / "mona_screen")
        ]
    ),
    (
        "Scientific figures",
        "generate_figures.py",
        [
            "--raw-dir", str(raw),
            "--out", str(out / "student_figures"),
            *mz_args
        ]
    ),
    (
        "Comprehensive results package",
        "build_results_package.py",
        [
            "--raw-dir", str(raw),
            "--screen-dir", str(out / "mona_screen"),
            "--out", str(out / "consolidated"),
            "--title", title,
            *metadata_args,
            *mz_args
        ]
    )
]

start = time.time()

print("=" * 60, flush=True)
print(f"PhytoOno v{VERSION}", flush=True)
print("From raw instrument data to chemical discovery",
      flush=True)
print("=" * 60, flush=True)
print("Project:", title, flush=True)
print("Raw data:", raw, flush=True)
print("Reference library:", library, flush=True)
print("Output:", out, flush=True)

with (out / "run_configuration.json").open(
    "w", encoding="utf-8"
) as handle:
    json.dump({
        "phytoono_version": VERSION,
        "configuration": config,
        "resolved_raw_directory": str(raw),
        "resolved_library": str(library),
        "resolved_output_directory": str(out),
        "python": sys.version
    }, handle, indent=4)

for i, (label, script, arguments) in enumerate(steps, 1):

    print(f"\n[{i}/{len(steps)}] {label}", flush=True)
    print("-" * 60, flush=True)

    subprocess.run(
        [sys.executable, str(SCRIPTS / script), *arguments],
        check=True
    )

print("\n" + "=" * 60)
print("PHYTOONO PIPELINE FINISHED")
print("Review QC summaries and any sample-level errors.")
print(f"Elapsed time: {(time.time()-start)/60:.2f} minutes")
print("Results:", out)
print("=" * 60)
