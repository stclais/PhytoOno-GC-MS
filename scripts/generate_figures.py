from pathlib import Path
import os
import numpy as np
import pandas as pd
import rainbow
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

import argparse

parser = argparse.ArgumentParser(
    description="PhytoOno individual sample figures"
)
parser.add_argument("--raw-dir", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument(
    "--mz-range", type=float, nargs=2,
    metavar=("MIN", "MAX"), default=None
)
args = parser.parse_args()

rawdir = args.raw_dir.resolve()
out = args.out.resolve()

if not rawdir.is_dir():
    raise NotADirectoryError(rawdir)

if not list(rawdir.glob("*.raw")):
    raise FileNotFoundError(f"No .raw entries in {rawdir}")

if args.mz_range and args.mz_range[0] >= args.mz_range[1]:
    parser.error("Minimum m/z must be less than maximum m/z")

out.mkdir(parents=True, exist_ok=True)

summary = []

def spectrum_at(data, index):
    n = len(data)
    apex = data[max(0,index-2):min(n,index+3)].mean(axis=0)
    backgrounds = []
    for a,b in ((index-25,index-15),(index+16,index+26)):
        a,b = max(0,a),min(n,b)
        if b>a:
            backgrounds.append(data[a:b].mean(axis=0))
    bg = np.mean(backgrounds,axis=0) if backgrounds else 0
    return np.maximum(apex-bg,0)

def ion_trace(data,masses,target):
    idx = np.argmin(abs(masses-target))
    return data[:,idx] if abs(masses[idx]-target)<0.51 else np.zeros(len(data))

for raw in sorted(rawdir.glob("*.raw")):
    print("Plotting",raw.stem,flush=True)
    try:
        run = rainbow.read(str(raw),bin_width=1.0)
        ms = next(
            f for f in run.datafiles
            if str(f.detector).upper()=="MS"
        )
        rt=np.asarray(ms.xlabels,dtype=float)
        mz=np.asarray(ms.ylabels,dtype=float)
        data=np.asarray(ms.data,dtype=float)
        tic=data.sum(axis=1)
        baseline=median_filter(tic,size=81,mode="nearest")
        corrected=np.maximum(tic-baseline,0)

        prominence=max(
            np.percentile(corrected,99)*0.015,
            corrected.max()*0.002
        )
        peaks,props=find_peaks(
            corrected,prominence=prominence,distance=8
        )
        ordered=sorted(
            peaks,key=lambda p:corrected[p],reverse=True
        )

        selected=[]
        for p in ordered:
            if all(abs(rt[p]-rt[q])>=0.25 for q in selected):
                selected.append(p)
            if len(selected)==2:
                break

        with PdfPages(out/f"{raw.stem}_student_figures.pdf") as pdf:
            # Figure 1: TIC
            fig,ax=plt.subplots(figsize=(11,5))
            ax.plot(rt,tic,color="navy",lw=.8)
            ax.set(title=f"{raw.stem}: Total Ion Chromatogram",
                   xlabel="Retention time (min)",
                   ylabel="Total ion current")
            ax.ticklabel_format(axis="y",style="sci",scilimits=(0,0))
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

            # Figure 2: baseline and corrected TIC
            fig,axs=plt.subplots(2,1,figsize=(11,7),sharex=True)
            axs[0].plot(rt,tic,lw=.7,label="Measured TIC")
            axs[0].plot(rt,baseline,lw=1.2,label="Estimated baseline")
            axs[0].legend()
            axs[0].set_ylabel("Intensity")
            axs[1].plot(rt,corrected,lw=.8,color="teal")
            axs[1].set(xlabel="Retention time (min)",
                       ylabel="Baseline-corrected TIC")
            fig.suptitle(f"{raw.stem}: Chromatographic QC")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

            # Figure 3: diagnostic ion traces
            fig,ax=plt.subplots(figsize=(11,5))
            for ion in (73,147,207):
                trace=ion_trace(data,mz,ion)
                if trace.max()>0:
                    ax.plot(rt,trace/trace.max(),
                            lw=.8,label=f"m/z {ion}")
            ax.set(title=f"{raw.stem}: Siloxane-associated ion traces",
                   xlabel="Retention time (min)",
                   ylabel="Intensity normalized per ion")
            ax.legend()
            ax.text(.02,.95,
                    "These ions are not exclusive to siloxanes.",
                    transform=ax.transAxes,va="top",fontsize=9)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

            # Figure 4: two measured example spectra
            fig,axs=plt.subplots(2,1,figsize=(11,8))
            for i,ax in enumerate(axs):
                if i>=len(selected):
                    ax.axis("off")
                    continue
                p=selected[i]
                spec=spectrum_at(data,p)
                if spec.max()>0:
                    relative=100*spec/spec.max()
                    ax.vlines(mz,0,relative,color="darkgreen",lw=.8)
                    top=np.argsort(spec)[-8:][::-1]
                    for j in top:
                        if relative[j]>5:
                            ax.text(mz[j],relative[j]+2,
                                    f"{mz[j]:.0f}",
                                    ha="center",fontsize=7)
                ax.set(
                    xlim=args.mz_range or (float(mz.min()), float(mz.max())),ylim=(0,115),
                    xlabel="m/z",
                    ylabel="Relative intensity (%)",
                    title=f"Example {i+1}: RT {rt[p]:.3f} min"
                )
                summary.append({
                    "sample":raw.stem,
                    "example":i+1,
                    "retention_time_min":round(rt[p],4),
                    "corrected_TIC":round(corrected[p],1),
                    "base_peak_mz":int(mz[np.argmax(spec)])
                })
            fig.suptitle(f"{raw.stem}: Measured EI spectra")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

        print("  Saved PDF",flush=True)

    except Exception as e:
        print("  ERROR:",str(e),flush=True)

pd.DataFrame(summary).to_csv(
    out/"example_spectra_summary.csv",index=False
)
print("\nCOMPLETE:",out)
