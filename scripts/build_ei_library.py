from pathlib import Path
from collections import Counter
import csv
import re

import argparse

parser = argparse.ArgumentParser(
    description="PhytoOno EI reference library preparation"
)
parser.add_argument("--source", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--report", type=Path, required=True)
args = parser.parse_args()

SOURCE = args.source.resolve()
OUTPUT = args.output.resolve()
REPORT = args.report.resolve()

if len({SOURCE, OUTPUT, REPORT}) != 3:
    raise ValueError("Source, output and report must be distinct")

if not SOURCE.is_file():
    raise FileNotFoundError(SOURCE)

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
REPORT.parent.mkdir(parents=True, exist_ok=True)

# Match complete MSP records by their Name: headers.
# This preserves original metadata and peak intensities.
text = SOURCE.read_text(encoding="utf-8-sig", errors="replace")
records = re.split(r"(?im)(?=^Name:\s*)", text)

counts = Counter()
included = 0

with OUTPUT.open("w", encoding="utf-8") as out, \
     REPORT.open("w", newline="", encoding="utf-8") as report:

    writer = csv.writer(report)
    writer.writerow([
        "record", "name", "instrument_type",
        "ionization_energy", "classification"
    ])

    for record in records:
        if not record.strip():
            continue

        fields = {}
        for line in record.splitlines():
            if ":" in line:
                key, value = line.split(":", 1)
                key = key.strip().lower()
                if key in {
                    "name", "instrument_type",
                    "ionization_energy"
                }:
                    fields[key] = value.strip()

        instrument = fields.get("instrument_type", "")
        energy = fields.get("ionization_energy", "Unknown")

        # Include instrument types explicitly identifying EI.
        is_ei = bool(re.search(
            r"(^EI(?:-|$)|(?:^|-)EI(?:-|$))",
            instrument.upper()
        ))

        if not is_ei:
            counts["Excluded: not explicitly EI"] += 1
            continue

        classification = (
            "70 eV"
            if re.fullmatch(r"\s*70\s*eV\s*", energy, re.I)
            else "Unknown energy"
            if energy == "Unknown"
            else "Other reported energy"
        )

        counts[classification] += 1
        included += 1

        out.write(record.strip() + "\n\n")

        writer.writerow([
            included,
            fields.get("name", ""),
            instrument,
            energy,
            classification
        ])

print("\n=== EI LIBRARY CREATED ===")
print(f"EI reference spectra: {included:,}")

for category, count in counts.items():
    print(f"{category}: {count:,}")

print("\nFiltered MSP:", OUTPUT)
print("Inventory:", REPORT)
print("COMPLETE")
