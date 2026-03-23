#!/usr/bin/env python3
"""Generate exome-wide CNV profile heatmap V2 — split by SD vs PD groups."""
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

SD_PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_8"]
PD_PATIENTS = ["Patient_5", "Patient_7", "Patient_9"]

MALE_PATIENTS = {"Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_5"}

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

BIN_SIZE = 1_000_000


def cn_to_state(cn):
    if cn <= 0:
        return 0   # deletion
    elif cn == 1:
        return 1   # shallow deletion
    elif cn == 2:
        return 2   # neutral
    elif cn == 3:
        return 3   # gain
    else:
        return 4   # amplification


def build_genome_bins():
    bins = []
    for chrom in CHROM_ORDER:
        size = CHROM_SIZES[chrom]
        for start in range(0, size, BIN_SIZE):
            end = min(start + BIN_SIZE, size)
            bins.append((chrom, start, end))
    return bins


def assign_cn_to_bins(bins, cns_df):
    states = np.full(len(bins), 2)
    for i, (chrom, bstart, bend) in enumerate(bins):
        overlapping = cns_df[
            (cns_df["chromosome"] == chrom) &
            (cns_df["start"] < bend) &
            (cns_df["end"] > bstart)
        ]
        if overlapping.empty:
            continue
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
            states[i] = cn_to_state(round(avg_cn))
    return states


def get_chrom_layout(bins):
    chrom_starts = {}
    chrom_mids = {}
    cum = 0
    for chrom in CHROM_ORDER:
        n_chrom_bins = sum(1 for b in bins if b[0] == chrom)
        chrom_starts[chrom] = cum
        chrom_mids[chrom] = cum + n_chrom_bins / 2
        cum += n_chrom_bins
    return chrom_starts, chrom_mids


def make_cmap():
    colors = [
        "#FFFFFF",   # -1: no data
        "#7B2D8E",   # 0: deletion (purple)
        "#4A90D9",   # 1: shallow deletion (blue)
        "#D0D0D0",   # 2: neutral (gray)
        "#E8A0B0",   # 3: gain (pink)
        "#CC2222",   # 4: amplification (red)
    ]
    cmap = ListedColormap(colors)
    bounds = [-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5]
    norm = BoundaryNorm(bounds, cmap.N)
    return cmap, norm


def build_matrix(patients, bins):
    n_bins = len(bins)
    matrix = np.full((len(patients), n_bins), 2)
    for pi, patient in enumerate(patients):
        print(f"  Processing {patient}...")
        pdir = os.path.join(DATA_DIR, patient)
        cns = pd.read_csv(os.path.join(pdir, "tumor.call.cns"), sep="\t")
        cns = cns[cns["chromosome"].isin(CHROM_ORDER)].copy()
        matrix[pi, :] = assign_cn_to_bins(bins, cns)
        if patient not in MALE_PATIENTS:
            for i, (chrom, _, _) in enumerate(bins):
                if chrom == "chrY":
                    matrix[pi, i] = -1
    return matrix


def draw_panel(ax, matrix, patients, bins, chrom_starts, chrom_mids, cmap, norm, title):
    n_patients = len(patients)

    ax.imshow(matrix, aspect="auto", cmap=cmap, norm=norm,
              interpolation="none", origin="upper")

    # Chromosome boundaries
    for chrom in CHROM_ORDER:
        x = chrom_starts[chrom]
        if x > 0:
            ax.axvline(x - 0.5, color="white", linewidth=1.0, zorder=3)

    # Horizontal gridlines
    for i in range(1, n_patients):
        ax.axhline(i - 0.5, color="white", linewidth=0.8, zorder=3)

    # X-axis
    labels = [c.replace("chr", "") for c in CHROM_ORDER]
    ax.set_xticks([chrom_mids[c] for c in CHROM_ORDER])
    ax.set_xticklabels(labels, fontsize=7, fontweight="bold")
    ax.tick_params(axis="x", length=0, pad=3)

    # Y-axis
    patient_labels = [p.replace("Patient_", "P") for p in patients]
    ax.set_yticks(range(n_patients))
    ax.set_yticklabels(patient_labels, fontsize=9, fontweight="bold")
    ax.tick_params(axis="y", length=0, pad=4)

    ax.set_title(title, fontsize=11, fontweight="bold", pad=8, loc="left")

    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
        sp.set_color("#333")


def main():
    bins = build_genome_bins()
    chrom_starts, chrom_mids = get_chrom_layout(bins)
    cmap, norm = make_cmap()

    print("Building SD matrix...")
    sd_matrix = build_matrix(SD_PATIENTS, bins)
    print("Building PD matrix...")
    pd_matrix = build_matrix(PD_PATIENTS, bins)

    # ── Figure ──
    fig, (ax_sd, ax_pd) = plt.subplots(
        2, 1, figsize=(20, 6.5),
        height_ratios=[len(SD_PATIENTS), len(PD_PATIENTS)],
        gridspec_kw={"hspace": 0.35}
    )

    fig.suptitle("Exome-Wide CNV Profile — LPL/WM Patients by Clinical Outcome",
                 fontsize=14, fontweight="bold", y=0.98)

    draw_panel(ax_sd, sd_matrix, SD_PATIENTS, bins, chrom_starts, chrom_mids,
               cmap, norm, "Stable Disease (SD)  n=5")
    draw_panel(ax_pd, pd_matrix, PD_PATIENTS, bins, chrom_starts, chrom_mids,
               cmap, norm, "Progressive Disease (PD)  n=3")

    # Legend
    legend_elements = [
        Patch(facecolor="#CC2222", edgecolor="#333", linewidth=0.5, label="Amplification (CN\u22654)"),
        Patch(facecolor="#E8A0B0", edgecolor="#333", linewidth=0.5, label="Gain (CN=3)"),
        Patch(facecolor="#D0D0D0", edgecolor="#333", linewidth=0.5, label="Neutral (CN=2)"),
        Patch(facecolor="#4A90D9", edgecolor="#333", linewidth=0.5, label="Shallow Deletion (CN=1)"),
        Patch(facecolor="#7B2D8E", edgecolor="#333", linewidth=0.5, label="Deletion (CN=0)"),
    ]
    fig.legend(handles=legend_elements, loc="lower center", ncol=5,
               fontsize=8, frameon=True, fancybox=True, shadow=False,
               edgecolor="#CCC", bbox_to_anchor=(0.5, -0.02))

    # Save
    out_dir = os.path.join(DATA_DIR, "Exome wide CNV profile LPL patient")
    os.makedirs(out_dir, exist_ok=True)

    out_png = os.path.join(out_dir, "Exome-wide CNV profile LPLpatient-V2.png")
    out_pdf = os.path.join(out_dir, "Exome-wide CNV profile LPLpatient-V2.pdf")

    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print(f"\nSaved: {out_png}")
    print(f"Saved: {out_pdf}")


if __name__ == "__main__":
    main()
