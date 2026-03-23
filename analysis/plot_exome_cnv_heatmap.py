#!/usr/bin/env python3
"""Generate exome-wide CNV profile heatmap (Supplementary Figure 11 style).

Y-axis: Patients 1-9
X-axis: Chromosomes 1-22, X, Y
Colors: gray=neutral, blue=shallow deletion, purple=deletion,
        pink=gain, red=amplification
"""
import sys
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

DATA_DIR = r"C:\Users\gabri\AppData\Local\Temp\cnv_viz"

PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4",
            "Patient_5", "Patient_7", "Patient_8", "Patient_9"]

MALE_PATIENTS = {"Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_5"}

# Use all chromosomes including Y
CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
    "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
    "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
    "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
}

BIN_SIZE = 1_000_000  # 1 Mb bins


def cn_to_state(cn):
    """Map copy number to categorical state.
    0 = deletion (CN=0)
    1 = shallow deletion (CN=1)
    2 = neutral (CN=2)
    3 = gain (CN=3)
    4 = amplification (CN>=4)
    """
    if cn <= 0:
        return 0  # deletion
    elif cn == 1:
        return 1  # shallow deletion
    elif cn == 2:
        return 2  # neutral
    elif cn == 3:
        return 3  # gain
    else:
        return 4  # amplification


def build_genome_bins():
    """Create 1Mb bins across the genome."""
    bins = []
    for chrom in CHROM_ORDER:
        size = CHROM_SIZES[chrom]
        for start in range(0, size, BIN_SIZE):
            end = min(start + BIN_SIZE, size)
            bins.append((chrom, start, end))
    return bins


def assign_cn_to_bins(bins, cns_df):
    """Assign CN state to each bin based on overlapping segments."""
    states = np.full(len(bins), 2)  # default neutral

    for i, (chrom, bstart, bend) in enumerate(bins):
        overlapping = cns_df[
            (cns_df["chromosome"] == chrom) &
            (cns_df["start"] < bend) &
            (cns_df["end"] > bstart)
        ]
        if overlapping.empty:
            continue

        # Weight by overlap
        total_overlap = 0
        weighted_cn = 0
        for _, seg in overlapping.iterrows():
            ov_start = max(bstart, seg["start"])
            ov_end = min(bend, seg["end"])
            ov_len = ov_end - ov_start
            if ov_len > 0:
                total_overlap += ov_len
                weighted_cn += ov_len * seg["cn"]

        if total_overlap > 0:
            avg_cn = weighted_cn / total_overlap
            # Round to nearest integer CN
            states[i] = cn_to_state(round(avg_cn))

    return states


def main():
    bins = build_genome_bins()
    n_bins = len(bins)
    n_patients = len(PATIENTS)

    print(f"Genome bins: {n_bins} ({BIN_SIZE/1e6:.0f} Mb each)")
    print(f"Patients: {n_patients}")

    # Build the heatmap matrix
    matrix = np.full((n_patients, n_bins), 2)  # neutral default

    for pi, patient in enumerate(PATIENTS):
        print(f"  Processing {patient}...")
        pdir = os.path.join(DATA_DIR, patient)
        cns_file = os.path.join(pdir, "tumor.call.cns")
        cns = pd.read_csv(cns_file, sep="\t")
        cns = cns[cns["chromosome"].isin(CHROM_ORDER)].copy()
        matrix[pi, :] = assign_cn_to_bins(bins, cns)

        # For female patients, set chrY bins to NaN (no data)
        if patient not in MALE_PATIENTS:
            for i, (chrom, _, _) in enumerate(bins):
                if chrom == "chrY":
                    matrix[pi, i] = -1  # mark as no data

    # ── Build chromosome boundaries for x-axis ──
    chrom_starts = {}
    chrom_mids = {}
    cum = 0
    for chrom in CHROM_ORDER:
        n_chrom_bins = sum(1 for b in bins if b[0] == chrom)
        chrom_starts[chrom] = cum
        chrom_mids[chrom] = cum + n_chrom_bins / 2
        cum += n_chrom_bins

    # ── Color map ──
    # -1 = no data (white), 0=deletion (purple), 1=shallow del (blue),
    # 2=neutral (gray), 3=gain (pink), 4=amplification (red)
    colors = [
        "#FFFFFF",   # -1: no data (white)
        "#7B2D8E",   # 0: deletion (purple)
        "#4A90D9",   # 1: shallow deletion (blue)
        "#D0D0D0",   # 2: neutral (gray)
        "#E8A0B0",   # 3: gain (pink)
        "#CC2222",   # 4: amplification (red)
    ]
    cmap = ListedColormap(colors)
    bounds = [-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5]
    norm = BoundaryNorm(bounds, cmap.N)

    # ── Plot ──
    fig, ax = plt.subplots(figsize=(20, 5))

    im = ax.imshow(matrix, aspect="auto", cmap=cmap, norm=norm,
                   interpolation="none", origin="upper")

    # Chromosome boundaries
    for chrom in CHROM_ORDER:
        x = chrom_starts[chrom]
        if x > 0:
            ax.axvline(x - 0.5, color="white", linewidth=1.0, zorder=3)

    # X-axis: chromosome labels
    labels = [c.replace("chr", "") for c in CHROM_ORDER]
    ax.set_xticks([chrom_mids[c] for c in CHROM_ORDER])
    ax.set_xticklabels(labels, fontsize=8, fontweight="bold")
    ax.tick_params(axis="x", length=0, pad=4)

    # Y-axis: patient labels
    patient_labels = [p.replace("Patient_", "P") for p in PATIENTS]
    ax.set_yticks(range(n_patients))
    ax.set_yticklabels(patient_labels, fontsize=9, fontweight="bold")
    ax.tick_params(axis="y", length=0, pad=4)

    # Horizontal gridlines between patients
    for i in range(1, n_patients):
        ax.axhline(i - 0.5, color="white", linewidth=0.8, zorder=3)

    # Title
    ax.set_title("Exome-Wide CNV Profile — LPL/WM Patients",
                 fontsize=14, fontweight="bold", pad=12)

    # Legend
    legend_elements = [
        Patch(facecolor="#CC2222", edgecolor="#333", linewidth=0.5, label="Amplification (CN\u22654)"),
        Patch(facecolor="#E8A0B0", edgecolor="#333", linewidth=0.5, label="Gain (CN=3)"),
        Patch(facecolor="#D0D0D0", edgecolor="#333", linewidth=0.5, label="Neutral (CN=2)"),
        Patch(facecolor="#4A90D9", edgecolor="#333", linewidth=0.5, label="Shallow Deletion (CN=1)"),
        Patch(facecolor="#7B2D8E", edgecolor="#333", linewidth=0.5, label="Deletion (CN=0)"),
    ]
    ax.legend(handles=legend_elements, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              fontsize=8, frameon=True, fancybox=True, shadow=False,
              edgecolor="#CCC", title="CN State", title_fontsize=9)

    # Clean up
    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
        sp.set_color("#333")

    plt.tight_layout()

    # Save
    out_dir = os.path.join(DATA_DIR, "Exome wide CNV profile LPL patient")
    os.makedirs(out_dir, exist_ok=True)

    out_png = os.path.join(out_dir, "Exome wide CNV profile LPL patient_V1.png")
    out_pdf = os.path.join(out_dir, "Exome wide CNV profile LPL patient_V1.pdf")

    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print(f"\nSaved: {out_png}")
    print(f"Saved: {out_pdf}")


if __name__ == "__main__":
    main()
