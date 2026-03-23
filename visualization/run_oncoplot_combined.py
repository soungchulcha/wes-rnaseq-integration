"""Generate combined oncoplot: Figure 12a, 12b-pre, 12b-post side by side.
Legend placed to the right of 12b-post.
"""
import modal, os, sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

ref_volume = modal.Volume.from_name("reference-genome", create_if_missing=True)
results_volume = modal.Volume.from_name("output-result", create_if_missing=True)

REF_DIR = "/ref"
RESULTS = "/results"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"

FIGURE_12A_DIR = f"{RESULTS}/figure_12a"
OUTPUT_DIR = f"{RESULTS}/figure_12"

WES_PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4",
                "Patient_5", "Patient_7", "Patient_8", "Patient_9"]

RNA_PATIENTS_LIST = ["Patient_1", "Patient_2", "Patient_3", "Patient_4",
                     "Patient_8", "Patient_9"]

RNA_PATIENTS = {
    "Patient_1": {"pre": "COHP_68593", "post": "COHP_68594"},
    "Patient_2": {"pre": "COHP_68563", "post": "COHP_68564"},
    "Patient_3": {"pre": "COHP_68566", "post": "COHP_68567"},
    "Patient_4": {"pre": "COHP_68569", "post": "COHP_68570"},
    "Patient_8": {"pre": "COHP_68596", "post": "COHP_68597"},
    "Patient_9": {"pre": "COHP_68572", "post": "COHP_68573"},
}

app = modal.App("oncoplot-combined")

img = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("pandas", "numpy", "matplotlib")
)

@app.function(image=img, volumes={RESULTS: results_volume}, timeout=3600, memory=8192, cpu=4)
def generate_combined():
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.gridspec import GridSpec

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    MUTATION_COLORS = {
        "Missense_Mutation": "#7FC8F8",
        "Nonsense_Mutation": "#E63946",
        "Frame_Shift": "#F4A261",
        "In_Frame_Ins": "#A7C957",
        "In_Frame_Del": "#A7C957",
        "Splice_Site": "#2D6A4F",
        "Multi_Hit": "#1D1D1D",
    }
    CODING_CLASSES = ["Missense_Mutation", "Nonsense_Mutation", "Frame_Shift",
                      "In_Frame_Ins", "In_Frame_Del", "Splice_Site"]

    # ── Load MAF data ──
    print("Loading MAF data...")
    all_mafs = []
    for p in WES_PATIENTS:
        maf_path = f"{FIGURE_12A_DIR}/{p}_annotated.maf"
        if os.path.exists(maf_path):
            df = pd.read_csv(maf_path, sep="\t")
            all_mafs.append(df)
    combined_maf = pd.concat(all_mafs, ignore_index=True)
    print(f"  Total variants: {len(combined_maf)}")

    # ── Build matrices ──
    def build_matrix(maf_df, patients, top_n=40):
        coding = maf_df[maf_df["Variant_Classification"].isin(CODING_CLASSES)].copy()
        gene_freq = coding.groupby("Hugo_Symbol")["Patient"].nunique().sort_values(ascending=False)
        top_genes = gene_freq.head(top_n).index.tolist()
        matrix = {}
        for gene in top_genes:
            matrix[gene] = {}
            for p in patients:
                gv = coding[(coding["Hugo_Symbol"] == gene) & (coding["Patient"] == p)]
                if len(gv) == 0: matrix[gene][p] = None
                elif len(gv) > 1: matrix[gene][p] = "Multi_Hit"
                else: matrix[gene][p] = gv.iloc[0]["Variant_Classification"]
        return matrix, top_genes

    # 12a: WES mutations
    matrix_12a, genes_12a = build_matrix(combined_maf, WES_PATIENTS, top_n=40)

    # 12b: RNA-confirmed (pre and post)
    def load_rna_confirmed(tp):
        confirmed_dfs = []
        for patient in RNA_PATIENTS_LIST:
            num = patient.replace("Patient_", "")
            if tp == "pre":
                vpath = f"{RESULTS}/WES_BulKrna Intergrate/WEs data_pre bulk_patient_{num}/variant_expression.tsv"
            else:
                vpath = f"{RESULTS}/WES_BulKrna Intergrate/WEs data_post bul_patient_{num}/variant_expression.tsv"
            if not os.path.exists(vpath): continue
            vdf = pd.read_csv(vpath, sep="\t")
            confirmed = vdf[vdf["variant_in_rna"] == "Y"].copy()
            confirmed["pos_key"] = confirmed["chrom"] + ":" + confirmed["pos"].astype(str)
            pmaf = combined_maf[combined_maf["Patient"] == patient].copy()
            pmaf["pos_key"] = pmaf["Chromosome"] + ":" + pmaf["Start_Position"].astype(str)
            merged = confirmed.merge(
                pmaf[["pos_key", "Hugo_Symbol", "Variant_Classification", "Patient"]],
                on="pos_key", how="inner")
            confirmed_dfs.append(merged)
        if confirmed_dfs:
            return pd.concat(confirmed_dfs, ignore_index=True)
        return pd.DataFrame()

    pre_maf = load_rna_confirmed("pre")
    post_maf = load_rna_confirmed("post")

    matrix_pre, genes_pre = build_matrix(pre_maf, RNA_PATIENTS_LIST, top_n=40) if len(pre_maf) > 0 else ({}, [])
    matrix_post, genes_post = build_matrix(post_maf, RNA_PATIENTS_LIST, top_n=40) if len(post_maf) > 0 else ({}, [])

    # Use the longest gene list for consistent Y-axis
    max_genes = max(len(genes_12a), len(genes_pre), len(genes_post))

    # ── PLOT: 2 large panels ──
    # Panel 1 (left): WES mutations (8 patients)
    # Panel 2 (right): RNA-seq confirmed Pre/Post side-by-side per patient
    #   X-axis: P1-Pre, P1-Post, P2-Pre, P2-Post, ... P9-Pre, P9-Post

    # Build combined Pre+Post matrix with interleaved columns
    all_rna_genes = set(genes_pre) | set(genes_post)
    # Sort by total frequency across both
    gene_freq_combined = {}
    for g in all_rna_genes:
        count = 0
        if g in matrix_pre:
            count += sum(1 for p in RNA_PATIENTS_LIST if matrix_pre[g].get(p) is not None)
        if g in matrix_post:
            count += sum(1 for p in RNA_PATIENTS_LIST if matrix_post[g].get(p) is not None)
        gene_freq_combined[g] = count
    rna_genes_sorted = sorted(all_rna_genes, key=lambda x: gene_freq_combined.get(x, 0), reverse=True)[:40]

    # Interleaved columns: P1-Pre, P1-Post, P2-Pre, P2-Post, ...
    rna_columns = []
    rna_col_labels = []
    for p in RNA_PATIENTS_LIST:
        num = p.replace("Patient_", "P")
        rna_columns.append((p, "pre"))
        rna_col_labels.append(f"{num}\nPre")
        rna_columns.append((p, "post"))
        rna_col_labels.append(f"{num}\nPost")

    # Build interleaved matrix
    rna_matrix_interleaved = {}
    for gene in rna_genes_sorted:
        rna_matrix_interleaved[gene] = {}
        for col_idx, (p, tp) in enumerate(rna_columns):
            src = matrix_pre if tp == "pre" else matrix_post
            if gene in src:
                rna_matrix_interleaved[gene][col_idx] = src[gene].get(p)
            else:
                rna_matrix_interleaved[gene][col_idx] = None

    def draw_panel(ax, matrix, genes, patients, plabels, title, is_interleaved=False):
        n_genes = len(genes)
        n_cols = len(patients) if not is_interleaved else len(plabels)
        if n_genes == 0: return

        for i, gene in enumerate(genes):
            for j in range(n_cols):
                y = n_genes - i - 1
                ax.add_patch(plt.Rectangle(
                    (j - 0.4, y - 0.15), 0.8, 0.3,
                    facecolor="#F0F0F0", edgecolor="white", linewidth=0.5))

                if is_interleaved:
                    variant = matrix[gene].get(j)
                else:
                    variant = matrix[gene].get(patients[j])

                if variant is not None:
                    color = MUTATION_COLORS.get(variant, "#999999")
                    ax.add_patch(plt.Rectangle(
                        (j - 0.35, y - 0.35), 0.7, 0.7,
                        facecolor=color, edgecolor="white", linewidth=0.5))

        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(-0.5, n_genes - 0.5)
        ax.set_xticks(range(n_cols))
        ax.set_xticklabels(plabels, fontsize=10, fontweight="bold")
        ax.set_yticks(range(n_genes))
        ax.set_yticklabels(reversed(genes), fontsize=10, fontstyle="italic")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_title(title, fontsize=14, fontweight="bold", pad=10)

        # Percentage
        for i, gene in enumerate(genes):
            if is_interleaved:
                n_mut = sum(1 for j in range(n_cols) if matrix[gene].get(j) is not None)
                total = n_cols
            else:
                n_mut = sum(1 for p in patients if matrix[gene].get(p) is not None)
                total = len(patients)
            pct = n_mut / total * 100
            ax.text(n_cols - 0.3, n_genes - i - 1, f"{pct:.0f}%",
                    ha="left", va="center", fontsize=8, fontweight="bold", color="#555")

        # Add vertical separator lines between patients (for interleaved)
        if is_interleaved:
            for k in range(1, 6):  # 6 patients
                ax.axvline(x=k * 2 - 0.5, color="#BDBDBD", linewidth=1.2, linestyle="-")

    n_wes_genes = len(genes_12a)
    n_rna_genes = len(rna_genes_sorted)
    max_g = max(n_wes_genes, n_rna_genes)

    fig = plt.figure(figsize=(30, max(12, max_g * 0.35 + 3)))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[8, 12, 1.5],
                  wspace=0.6, left=0.06, right=0.95, top=0.93, bottom=0.05)

    # Panel 1: WES mutations
    ax1 = fig.add_subplot(gs[0, 0])
    wes_labels = [p.replace("Patient_", "P") for p in WES_PATIENTS]
    draw_panel(ax1, matrix_12a, genes_12a, WES_PATIENTS, wes_labels,
               "Mutations found in WES data")

    # Panel 2: RNA-seq Pre/Post interleaved
    ax2 = fig.add_subplot(gs[0, 1])
    draw_panel(ax2, rna_matrix_interleaved, rna_genes_sorted, None, rna_col_labels,
               "WES mutations confirmed by RNA-seq (Pre / Post per patient)",
               is_interleaved=True)

    # Legend
    ax_leg = fig.add_subplot(gs[0, 2])
    ax_leg.axis("off")
    legend_map = {"Missense_Mutation": "Missense", "Nonsense_Mutation": "Nonsense",
                  "Frame_Shift": "Frame Shift", "In_Frame_Ins": "In Frame",
                  "Splice_Site": "Splice Site", "Multi_Hit": "Multi Hit"}
    seen = set()
    patches = []
    for key, label in legend_map.items():
        if label not in seen:
            patches.append(mpatches.Patch(facecolor=MUTATION_COLORS[key], edgecolor="white", label=label))
            seen.add(label)
    ax_leg.legend(handles=patches, loc="center left", ncol=1,
                  fontsize=12, frameon=True, framealpha=0.9, edgecolor="#ddd",
                  title="Variant Type", title_fontsize=13)

    fig.suptitle("Integrated WES + RNA-seq Mutation Analysis", fontsize=18, fontweight="bold")

    fig.savefig(f"{OUTPUT_DIR}/WES+RNAseq_V3.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{OUTPUT_DIR}/WES+RNAseq_V3.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {OUTPUT_DIR}/WES+RNAseq_V3.png/pdf")

    results_volume.commit()
    return {"status": "success"}

@app.local_entrypoint()
def main():
    result = generate_combined.remote()
    print(f"Result: {result}")
