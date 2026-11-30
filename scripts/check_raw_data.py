from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rainbow

import argparse

parser = argparse.ArgumentParser(
    description="PhytoOno raw data validation"
)
parser.add_argument("--raw-dir", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()

rawdir = args.raw_dir.resolve()
outdir = args.out.resolve()

if not rawdir.is_dir():
    raise NotADirectoryError(rawdir)

if not list(rawdir.glob("*.raw")):
    raise FileNotFoundError(f"No .raw entries in {rawdir}")

outdir.mkdir(parents=True, exist_ok=True)

summary = []

for raw in sorted(rawdir.glob("*.raw")):
    print(f"\nProcessing {raw.name}", flush=True)

    try:
        run = rainbow.read(str(raw), bin_width=1.0)

        for f in run.datafiles:
            if str(f.detector).upper() != "MS":
                continue

            rt = np.asarray(f.xlabels, dtype=float)
            mz = np.asarray(f.ylabels, dtype=float)
            data = np.asarray(f.data, dtype=float)

            tic = data.sum(axis=1)

            pd.DataFrame({
                "retention_time_min": rt,
                "total_ion_current": tic
            }).to_csv(
                outdir / f"{raw.stem}_TIC.csv",
                index=False
            )

            plt.figure(figsize=(11, 4))
            plt.plot(rt, tic, linewidth=0.8)
            plt.xlabel("Retention time (min)")
            plt.ylabel("Total ion current")
            plt.title(raw.stem)
            plt.tight_layout()
            plt.savefig(
                outdir / f"{raw.stem}_TIC.png",
                dpi=160
            )
            plt.close()

            summary.append({
                "sample": raw.stem,
                "status": "OK",
                "scans": len(rt),
                "mz_min": float(mz.min()),
                "mz_max": float(mz.max()),
                "rt_start": float(rt.min()),
                "rt_end": float(rt.max()),
                "max_TIC": float(tic.max())
            })

            print(
                f"  OK: {len(rt)} scans, "
                f"m/z {mz.min():.0f}-{mz.max():.0f}, "
                f"RT {rt.min():.2f}-{rt.max():.2f} min",
                flush=True
            )

    except Exception as e:
        print("ERROR:", e, flush=True)
        summary.append({
            "sample": raw.stem,
            "status": f"ERROR: {e}"
        })

pd.DataFrame(summary).to_csv(
    outdir / "sample_quality_summary.csv",
    index=False
)

print("\n=== COMPLETE ===")
print(pd.DataFrame(summary).to_string(index=False))
print("\nResults:", outdir)
