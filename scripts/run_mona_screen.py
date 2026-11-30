from pathlib import Path
import csv
import re
import numpy as np
import pandas as pd
import rainbow
from scipy.signal import find_peaks
from scipy.ndimage import median_filter
from scipy.sparse import csr_matrix
from matchms.importing import load_from_msp

import argparse

parser = argparse.ArgumentParser(
    description="PhytoOno GC-EI-MS spectral screening"
)
parser.add_argument("--raw-dir", type=Path, required=True)
parser.add_argument("--library", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()

RAW_DIR = args.raw_dir.resolve()
LIBRARY = args.library.resolve()
OUT = args.out.resolve()

if not RAW_DIR.is_dir():
    raise NotADirectoryError(RAW_DIR)

if not list(RAW_DIR.glob("*.raw")):
    raise FileNotFoundError(
        f"No .raw entries found in {RAW_DIR}"
    )

if not LIBRARY.is_file():
    raise FileNotFoundError(LIBRARY)

OUT.mkdir(parents=True, exist_ok=True)

MAX_MZ = 1000
MAX_PEAKS = 100000
TOP_MATCHES = 3

def nominal_vector(mz, intensity):
    v = np.zeros(MAX_MZ + 1, dtype=np.float64)
    mz = np.asarray(mz, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    good = (
        np.isfinite(mz) & np.isfinite(intensity)
        & (intensity > 0) & (mz >= 0)
        & (mz <= MAX_MZ)
    )
    bins = np.rint(mz[good]).astype(int)
    np.add.at(v, bins, intensity[good])
    return v

def normalize(v):
    v = np.maximum(v, 0)
    norm = np.linalg.norm(v)
    return v / norm if norm > 0 else v

def metadata_name(s):
    for key in ("compound_name", "name", "title"):
        val = s.get(key)
        if val:
            return str(val)
    return "Unknown"

def metadata_text(s, key):
    val = s.get(key)
    return "" if val is None else str(val)

print("Loading MoNA EI library...", flush=True)
if not LIBRARY.exists():
    raise FileNotFoundError(LIBRARY)

rows = []
cols = []
vals = []
names = []
formulas = []
inchikeys = []

for spec in load_from_msp(str(LIBRARY)):
    if spec is None or spec.peaks is None:
        continue
    vec = normalize(nominal_vector(
        spec.peaks.mz, spec.peaks.intensities
    ))
    if not np.any(vec):
        continue
    index = len(names)
    nonzero = np.flatnonzero(vec)
    rows.extend([index] * len(nonzero))
    cols.extend(nonzero.tolist())
    vals.extend(vec[nonzero].tolist())
    names.append(metadata_name(spec))
    formulas.append(metadata_text(spec, "formula"))
    inchikeys.append(metadata_text(spec, "inchikey"))

if not names:
    raise RuntimeError("No usable MoNA reference spectra loaded")

library_matrix = csr_matrix(
    (vals, (rows, cols)),
    shape=(len(names), MAX_MZ + 1),
    dtype=np.float64
)

print(f"Loaded {len(names)} EI spectra", flush=True)

all_results = []
all_spectra = []

siloxane_name = re.compile(
    r"siloxane|silicone|cyclomethicone|"
    r"hexamethylcyclotrisiloxane|"
    r"octamethylcyclotetrasiloxane|"
    r"decamethylcyclopentasiloxane",
    re.IGNORECASE
)

for raw in sorted(RAW_DIR.glob("*.raw")):
    print("\nProcessing:", raw.name, flush=True)
    run = rainbow.read(str(raw), bin_width=1.0)

    ms_files = [
        f for f in run.datafiles
        if str(f.detector).upper() == "MS"
    ]
    if not ms_files:
        print("No MS data found; skipping")
        continue

    f = ms_files[0]
    rt = np.asarray(f.xlabels, dtype=float)
    mz = np.asarray(f.ylabels, dtype=float)
    data = np.asarray(f.data, dtype=float)

    if data.shape != (len(rt), len(mz)):
        raise ValueError(
            f"Unexpected matrix shape: {data.shape}"
        )

    tic = data.sum(axis=1)
    baseline = median_filter(tic, size=81, mode="nearest")
    corrected = np.maximum(tic - baseline, 0)

    prominence = max(
        float(np.percentile(corrected, 99)) * 0.015,
        float(np.max(corrected)) * 0.002
    )

    peaks, properties = find_peaks(
        corrected,
        prominence=prominence,
        distance=8
    )

    if len(peaks) > MAX_PEAKS:
        order = np.argsort(
            properties["prominences"]
        )[-MAX_PEAKS:]
        peaks = peaks[order]

    peaks = np.sort(peaks)
    print("Candidate peaks:", len(peaks), flush=True)

    for peak_no, p in enumerate(peaks, 1):
        # Average 5 scans near apex
        lo = max(0, p - 2)
        hi = min(len(rt), p + 3)
        apex_spectrum = data[lo:hi].mean(axis=0)

        # Estimate background 15-25 scans on either side
        left = data[max(0, p-25):max(0, p-15)]
        right = data[min(len(rt), p+16):min(len(rt), p+26)]
        backgrounds = [
            x.mean(axis=0)
            for x in (left, right)
            if len(x) > 0
        ]

        if backgrounds:
            background = np.mean(backgrounds, axis=0)
        else:
            background = np.zeros_like(apex_spectrum)

        spectrum = np.maximum(
            apex_spectrum - background, 0
        )

        query = normalize(nominal_vector(mz, spectrum))
        if not np.any(query):
            continue

        scores = np.asarray(
            library_matrix @ query
        ).ravel()

        top = np.argsort(scores)[-TOP_MATCHES:][::-1]

        base_mz = int(mz[np.argmax(spectrum)])
        total_signal = float(spectrum.sum())

        # Diagnostic only: not sufficient for exclusion
        ion_intensity = {
            ion: float(spectrum[np.argmin(abs(mz-ion))])
            if np.min(abs(mz-ion)) < 0.51 else 0.0
            for ion in (73, 147, 207, 281, 355)
        }
        ion_total = sum(ion_intensity.values())
        siloxane_fraction = (
            ion_total / total_signal
            if total_signal > 0 else 0.0
        )

        for rank, idx in enumerate(top, 1):
            name = names[int(idx)]
            score = float(scores[int(idx)])

            probable_siloxane = bool(
                siloxane_name.search(name)
                and score >= 0.70
            )
            diagnostic_ions = (
                siloxane_fraction >= 0.35
                and ion_intensity[73] > 0
                and (
                    ion_intensity[147] > 0
                    or ion_intensity[207] > 0
                )
            )

            if probable_siloxane:
                flag = "Probable siloxane"
            elif diagnostic_ions:
                flag = "Review siloxane ions"
            elif score < 0.65:
                flag = "Low similarity"
            else:
                flag = "Tentative match"

            all_results.append({
                "sample": raw.stem,
                "peak_number": peak_no,
                "retention_time_min": round(float(rt[p]), 4),
                "tic_apex": round(float(tic[p]), 1),
                "corrected_tic_apex": round(
                    float(corrected[p]), 1
                ),
                "base_peak_mz": base_mz,
                "match_rank": rank,
                "compound_name": name,
                "formula": formulas[int(idx)],
                "inchikey": inchikeys[int(idx)],
                "cosine_similarity": round(score, 4),
                "siloxane_ion_fraction": round(
                    siloxane_fraction, 4
                ),
                "screening_flag": flag
            })

        # Save the extracted spectrum for auditing
        for mass, intensity in zip(mz, spectrum):
            if intensity > 0:
                all_spectra.append({
                    "sample": raw.stem,
                    "peak_number": peak_no,
                    "retention_time_min": round(
                        float(rt[p]), 4
                    ),
                    "mz": float(mass),
                    "background_corrected_intensity":
                        float(intensity)
                })

    pd.DataFrame({
        "retention_time_min": rt,
        "tic": tic,
        "estimated_baseline": baseline,
        "corrected_tic": corrected
    }).to_csv(
        OUT / f"{raw.stem}_chromatogram.csv",
        index=False
    )

results = pd.DataFrame(all_results)
if results.empty:
    print("No matching results generated.")
else:
    results.to_csv(
        OUT / "MoNA_top3_matches.csv",
        index=False
    )

    best = results[
        results["match_rank"] == 1
    ].copy()

    best.to_csv(
        OUT / "best_matches.csv",
        index=False
    )

    print("\nPRELIMINARY SUMMARY")
    print(
        best.groupby("sample").agg(
            peaks=("peak_number", "count"),
            median_similarity=("cosine_similarity", "median")
        ).to_string()
    )

pd.DataFrame(all_spectra).to_csv(
    OUT / "extracted_peak_spectra.csv",
    index=False
)

print("\nResults directory:", OUT)
print("MONA SCREEN COMPLETE")
