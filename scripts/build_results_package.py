from pathlib import Path
import os, re, textwrap
import numpy as np
import pandas as pd
import rainbow
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.ndimage import median_filter
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

import argparse
import json

parser = argparse.ArgumentParser(
    description="PhytoOno comprehensive results package"
)
parser.add_argument("--raw-dir", type=Path, required=True)
parser.add_argument("--screen-dir", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--title", default="GC/MS Research Results")
parser.add_argument("--metadata", type=Path, default=None)
parser.add_argument(
    "--mz-range", type=float, nargs=2,
    metavar=("MIN", "MAX"), default=None
)
args = parser.parse_args()

RAW = args.raw_dir.resolve()
SOURCE = args.screen_dir.resolve()
OUT = args.out.resolve()

if not RAW.is_dir():
    raise NotADirectoryError(RAW)

if not SOURCE.is_dir():
    raise NotADirectoryError(SOURCE)

if args.mz_range and args.mz_range[0] >= args.mz_range[1]:
    parser.error("Minimum m/z must be less than maximum m/z")

metadata = {}

if args.metadata:
    with args.metadata.open(encoding="utf-8") as handle:
        metadata = json.load(handle)

OUT.mkdir(parents=True, exist_ok=True)

PDF = OUT / "PhytoOno_student_atlas.pdf"
XLSX = OUT / "PhytoOno_comprehensive_results.xlsx"

matches = pd.read_csv(SOURCE / "MoNA_top3_matches.csv")
best = pd.read_csv(SOURCE / "best_matches.csv")
spectra = pd.read_csv(SOURCE / "extracted_peak_spectra.csv")

for frame in (matches, best, spectra):
    frame["sample"] = frame["sample"].astype(str)
    frame["peak_number"] = frame["peak_number"].astype(int)

matches["match_rank"] = matches["match_rank"].astype(int)
matches = matches.sort_values(
    ["sample", "peak_number", "match_rank"]
)

notes = metadata.get("sample_preparations", {})

samples = sorted(best["sample"].unique())

# Store the same extracted spectra used for MoNA matching.
spectrum_groups = {
    (sample, int(peak)): group
    for (sample, peak), group in spectra.groupby(
        ["sample", "peak_number"], sort=False
    )
}

match_groups = {
    (sample, int(peak)): group.sort_values("match_rank")
    for (sample, peak), group in matches.groupby(
        ["sample", "peak_number"], sort=False
    )
}

def classify(row):
    name = str(row.get("compound_name", ""))
    score = float(row.get("cosine_similarity", 0))
    old = str(row.get("screening_flag", ""))

    if re.search(
        r"siloxane|silicone|cyclomethicone",
        name, re.I
    ):
        return "Review: possible siloxane"
    if re.search(
        r"phthalate|dibutyl phthalate|dioctyl phthalate",
        name, re.I
    ):
        return "Review: possible plasticizer"
    if re.search(
        r"trimethylsilyl|trimethylsiloxy|\bTMS\b",
        name, re.I
    ):
        return "Review: derivatized library match"
    if "siloxane" in old.lower():
        return "Review: siloxane-associated ions"
    if score < 0.65:
        return "Low spectral similarity"
    return "Tentative library match"

# Workbook
wb = Workbook()
readme = wb.active
readme.title = "Read Me"
summary_ws = wb.create_sheet("Sample Summary")
peaks_ws = wb.create_sheet("Consolidated Peaks")
matches_ws = wb.create_sheet("All Library Matches")
example_ws = wb.create_sheet("Example Spectra")
chrom_ws = wb.create_sheet("Chromatograms")
qc_ws = wb.create_sheet("QC Flags")

readme_rows = [
    [args.title],
    ["Instrument data", "Original RAW directories decoded with Rainbow"],
    ["Library", "MoNA EI reference spectra"],
    ["Match scores", "Nominal-mass cosine similarity (0–1)"],
    ["Identification", "All compound assignments are tentative"],
    ["Top matches", "Three candidates retained for each peak"],
    ["Peak detection", "Baseline-corrected TIC local maxima"],
    ["Spectral extraction",
     "Five scans near apex, with local background subtraction"],
    ["Deconvolution", "Not performed; coelution remains possible"],
    ["Retention index", "Not calculated"],
    ["Derivatization",
     metadata.get("derivatization", "Not specified")],
    ["Sample preparations",
     "See Sample Summary; not specified unless noted"],
    ["QC caution",
     "Siloxane ions are not specific to siloxanes"],
    ["Interpretation",
     "Spectral similarity does not establish compound identity"],
    ["Biological activity",
     "Cannot be inferred from GC/MS detection alone"],
    ["Peak intensity",
     "Not normalized across different samples"],
    ["Data provenance",
     metadata.get("provenance", "Original RAW data and PhytoOno screening results")]
]
for row in readme_rows:
    readme.append(row)

summary_ws.append([
    "Sample", "Preparation", "Detected peaks",
    "Median cosine", "Maximum TIC",
    "RT start (min)", "RT end (min)",
    "Scans", "m/z minimum", "m/z maximum"
])

peak_headers = [
    "Sample", "Peak number", "RT (min)",
    "Corrected TIC apex", "Base peak m/z",
    "Match 1", "Score 1",
    "Match 2", "Score 2",
    "Match 3", "Score 3",
    "QC classification",
    "Siloxane ion fraction",
    "Diagnostic ions (top 8)"
]
peaks_ws.append(peak_headers)

matches_ws.append(list(matches.columns))
example_ws.append([
    "Sample", "Example", "Peak number",
    "RT (min)", "m/z",
    "Background-corrected intensity",
    "Relative intensity (%)",
    "Top MoNA candidate", "Top score"
])
chrom_ws.append([
    "Sample", "RT (min)", "TIC",
    "Estimated baseline", "Corrected TIC"
])
qc_ws.append(peak_headers)

for row in matches.itertuples(index=False, name=None):
    matches_ws.append([
        None if pd.isna(x) else (
            x.item() if isinstance(x, np.generic) else x
        )
        for x in row
    ])

def select_examples(subset):
    ordered = subset.sort_values(
        "corrected_tic_apex", ascending=False
    )
    chosen = []
    for _, record in ordered.iterrows():
        if all(
            abs(float(record["retention_time_min"]) -
                float(prev["retention_time_min"])) >= .25
            for prev in chosen
        ):
            chosen.append(record)
        if len(chosen) == 2:
            break
    return chosen

def example_spectrum(sample, peak):
    group = spectrum_groups.get((sample, int(peak)))
    if group is None or group.empty:
        return np.array([]), np.array([])
    return (
        group["mz"].to_numpy(float),
        group["background_corrected_intensity"].to_numpy(float)
    )

with PdfPages(PDF) as pdf:
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(.08, .80, "PhytoOno | GC/MS STUDENT ATLAS",
             fontsize=27, weight="bold")
    fig.text(.08, .70, args.title,
             fontsize=19)
    fig.text(.08, .58,
             f"{len(samples)} samples | GC–EI–MS | MoNA",
             fontsize=14)
    fig.text(
        .08, .39,
        "Measured chromatograms and example EI spectra\n"
        "with three candidate library identifications.\n\n"
        "All identifications are tentative.\n"
        "Sample preparations are documented when available.",
        fontsize=12, linespacing=1.6
    )
    fig.text(
        .08, .12,
        "Educational and exploratory research use",
        fontsize=11
    )
    pdf.savefig(fig)
    plt.close(fig)

    for sample in samples:
        print("Building:", sample, flush=True)
        raw = RAW / f"{sample}.raw"
        if not raw.is_dir():
            raise FileNotFoundError(raw)

        run = rainbow.read(str(raw), bin_width=1.0)
        ms = next(
            f for f in run.datafiles
            if str(f.detector).upper() == "MS"
        )

        rt = np.asarray(ms.xlabels, dtype=float)
        mz = np.asarray(ms.ylabels, dtype=float)
        data = np.asarray(ms.data, dtype=float)

        tic = data.sum(axis=1)
        baseline = median_filter(tic, size=81, mode="nearest")
        corrected = np.maximum(tic - baseline, 0)

        subset = best[best["sample"] == sample].copy()
        examples = select_examples(subset)

        summary_ws.append([
            sample,
            notes.get(sample, "Not specified"),
            len(subset),
            float(subset["cosine_similarity"].median()),
            float(tic.max()),
            float(rt.min()),
            float(rt.max()),
            len(rt),
            float(mz.min()),
            float(mz.max())
        ])

        # One row per chromatographic peak
        for _, record in subset.sort_values(
            "retention_time_min"
        ).iterrows():
            peak = int(record["peak_number"])
            candidates = match_groups.get((sample, peak))
            values = []
            if candidates is not None:
                for _, m in candidates.head(3).iterrows():
                    values += [
                        str(m["compound_name"]),
                        float(m["cosine_similarity"])
                    ]
            while len(values) < 6:
                values.append(None)

            masses, intensities = example_spectrum(sample, peak)
            if len(intensities):
                order = np.argsort(intensities)[-8:][::-1]
                ions = ", ".join(
                    f"{masses[i]:.0f}" for i in order
                    if intensities[i] > 0
                )
            else:
                ions = ""

            flag = classify(record)
            siloxane_fraction = record.get(
                "siloxane_ion_fraction", None
            )
            if pd.isna(siloxane_fraction):
                siloxane_fraction = None

            row = [
                sample, peak,
                float(record["retention_time_min"]),
                float(record["corrected_tic_apex"]),
                int(record["base_peak_mz"]),
                *values, flag,
                siloxane_fraction, ions
            ]
            peaks_ws.append(row)

            if flag.startswith("Review") or flag.startswith("Low"):
                qc_ws.append(row)

        # Full chromatogram, one scan per row
        for t, y, b, c in zip(rt, tic, baseline, corrected):
            chrom_ws.append([
                sample, float(t), float(y),
                float(b), float(c)
            ])

        # Page 1: TIC
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.plot(rt, tic, lw=.8, color="#245478")
        for record in examples:
            t = float(record["retention_time_min"])
            ax.axvline(t, color="#c87c38",
                       ls="--", alpha=.8)
            ax.text(
                t, .91, f"{t:.3f}",
                rotation=90, fontsize=9,
                transform=ax.get_xaxis_transform()
            )
        ax.set(
            title=f"{sample} — Total Ion Chromatogram",
            xlabel="Retention time (min)",
            ylabel="Total ion current"
        )
        ax.ticklabel_format(
            axis="y", style="sci", scilimits=(0,0)
        )
        ax.grid(alpha=.2)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Page 2: chromatographic QC
        fig, axes = plt.subplots(
            2, 1, figsize=(11, 8.5), sharex=True
        )
        axes[0].plot(rt, tic, lw=.8, label="TIC")
        axes[0].plot(rt, baseline, lw=1,
                     label="Estimated baseline")
        axes[0].legend()
        axes[0].set_ylabel("Intensity")

        for ion in (73, 147, 207):
            j = int(np.argmin(abs(mz - ion)))
            if abs(mz[j] - ion) <= .51:
                trace = data[:, j]
                if trace.max() > 0:
                    axes[1].plot(
                        rt, trace/trace.max(),
                        lw=.8, label=f"m/z {ion}"
                    )
        axes[1].legend()
        axes[1].set(
            xlabel="Retention time (min)",
            ylabel="Ion intensity (normalized)"
        )
        fig.suptitle(
            f"{sample} — Baseline and diagnostic-ion QC"
        )
        fig.text(
            .08, .03,
            "m/z 73, 147 and 207 are associated with "
            "siloxanes but are not unique to them.",
            fontsize=9
        )
        fig.tight_layout(rect=(0,.05,1,.95))
        pdf.savefig(fig)
        plt.close(fig)

        # Page 3: measured spectra and library candidates
        fig, axes = plt.subplots(
            2, 1, figsize=(11, 8.5)
        )
        for example_no, (ax, record) in enumerate(
            zip(axes, examples), 1
        ):
            peak = int(record["peak_number"])
            t = float(record["retention_time_min"])
            masses, intensities = example_spectrum(
                sample, peak
            )

            candidates = match_groups.get((sample, peak))
            names = []
            top_name, top_score = "", None

            if candidates is not None:
                for _, m in candidates.head(3).iterrows():
                    name = str(m["compound_name"])
                    score = float(m["cosine_similarity"])
                    if not top_name:
                        top_name, top_score = name, score
                    name = textwrap.shorten(
                        name, width=48, placeholder="..."
                    )
                    names.append(
                        f'{int(m["match_rank"])}. '
                        f'{name} ({score:.3f})'
                    )

            if len(intensities) and intensities.max() > 0:
                relative = 100*intensities/intensities.max()
                ax.vlines(
                    masses, 0, relative,
                    color="#237c70", lw=.8
                )
                order = np.argsort(relative)[-8:][::-1]
                for j in order:
                    if relative[j] >= 12:
                        ax.text(
                            masses[j], relative[j]+2,
                            f"{masses[j]:.0f}",
                            ha="center", fontsize=7
                        )
                for mass, intensity, rel in zip(
                    masses, intensities, relative
                ):
                    if intensity > 0:
                        example_ws.append([
                            sample, example_no, peak, t,
                            float(mass), float(intensity),
                            float(rel), top_name, top_score
                        ])

            ax.set(
                xlim=args.mz_range or (float(mz.min()), float(mz.max())), ylim=(0,125),
                xlabel="m/z",
                ylabel="Relative intensity (%)",
                title=f"Measured peak {peak} — "
                      f"RT {t:.3f} min"
            )
            ax.text(
                .99, .97,
                "\n".join(names) or "No library matches",
                transform=ax.transAxes,
                va="top", ha="right", fontsize=8,
                bbox=dict(
                    facecolor="white",
                    alpha=.9, edgecolor="#cccccc"
                )
            )

        fig.suptitle(
            f"{sample} — Measured EI spectra "
            "and top three MoNA matches",
            fontsize=13
        )
        fig.tight_layout(rect=(0,0,1,.95))
        pdf.savefig(fig)
        plt.close(fig)

# Format workbook
widths = {
    "Read Me": [29, 105],
    "Sample Summary": [26, 26, 18, 20, 20, 18, 18, 12, 16, 16],
    "Consolidated Peaks": [
        26, 14, 15, 22, 17,
        52, 14, 52, 14, 52, 14,
        37, 23, 40
    ],
    "All Library Matches": [],
    "Example Spectra": [26, 12, 15, 15, 12, 32, 24, 55, 15],
    "Chromatograms": [26, 17, 22, 23, 23],
    "QC Flags": [
        26, 14, 15, 22, 17,
        52, 14, 52, 14, 52, 14,
        37, 23, 40
    ]
}

for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    ws.sheet_view.showGridLines = False

    if ws.title != "Read Me":
        ws.auto_filter.ref = ws.dimensions

    for cell in ws[1]:
        cell.fill = PatternFill(
            "solid", fgColor="17365D"
        )
        cell.font = Font(
            color="FFFFFF", bold=True
        )
        cell.alignment = Alignment(
            vertical="center", wrap_text=True
        )
    ws.row_dimensions[1].height = 32

    custom = widths.get(ws.title, [])
    for j in range(1, ws.max_column + 1):
        width = custom[j-1] if j <= len(custom) else 22
        ws.column_dimensions[
            get_column_letter(j)
        ].width = width

    if ws.title == "Read Me":
        for row in ws.iter_rows(min_row=2, max_col=1):
            row[0].font = Font(bold=True, color="17365D")

# Numerical formats
for ws in (peaks_ws, qc_ws):
    for row in ws.iter_rows(min_row=2):
        for idx in (7,9,11):
            row[idx-1].number_format = "0.0000"
        row[2].number_format = "0.0000"
        row[3].number_format = "0.00E+00"

for row in summary_ws.iter_rows(min_row=2):
    row[3].number_format = "0.0000"
    row[4].number_format = "0.00E+00"

for row in chrom_ws.iter_rows(min_row=2):
    row[1].number_format = "0.0000"

wb.save(XLSX)

print("\n=== COMPLETE ===")
print("Student PDF:", PDF)
print("Excel workbook:", XLSX)
print("Samples:", len(samples))
print("Detected peaks:", len(best))
print("Library matches:", len(matches))
print("QC review rows:", qc_ws.max_row-1)
print("Workbook worksheets:", len(wb.worksheets))
