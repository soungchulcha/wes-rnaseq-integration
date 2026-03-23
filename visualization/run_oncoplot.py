"""Oncoplot Generation Pipeline (Supplementary Fig. 12a/12b style).

Annotates somatic variants using GENCODE GTF + pysam (no SnpEff needed).
Generates:
  - Figure 12a: WES somatic mutation oncoplot (8 patients)
  - Figure 12b-pre: RNA-seq confirmed mutations (pre-treatment, 6 patients)
  - Figure 12b-post: RNA-seq confirmed mutations (post-treatment, 6 patients)

Usage:
    modal run run_oncoplot.py
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

REF_VOLUME_NAME = "reference-genome"
RESULTS_VOLUME_NAME = "output-result"

ref_volume = modal.Volume.from_name(REF_VOLUME_NAME, create_if_missing=True)
results_volume = modal.Volume.from_name(RESULTS_VOLUME_NAME, create_if_missing=True)

REF_DIR = "/ref"
RESULTS = "/results"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"

WES_PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4",
                "Patient_5", "Patient_7", "Patient_8", "Patient_9"]

RNA_PATIENTS = {
    "Patient_1": {"pre": "COHP_68593", "post": "COHP_68594"},
    "Patient_2": {"pre": "COHP_68563", "post": "COHP_68564"},
    "Patient_3": {"pre": "COHP_68566", "post": "COHP_68567"},
    "Patient_4": {"pre": "COHP_68569", "post": "COHP_68570"},
    "Patient_8": {"pre": "COHP_68596", "post": "COHP_68597"},
    "Patient_9": {"pre": "COHP_68572", "post": "COHP_68573"},
}

FIGURE_12A_DIR = f"{RESULTS}/figure_12a"
FIGURE_12B_PRE_DIR = f"{RESULTS}/figure_12b_pre"
FIGURE_12B_POST_DIR = f"{RESULTS}/figure_12b_post"

app = modal.App("oncoplot-generation")

oncoplot_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
    )
    .run_commands(
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("pandas", "numpy", "matplotlib", "seaborn", "pysam")
)


# =============================================================================
# SINGLE FUNCTION: ANNOTATE ALL + GENERATE ALL ONCOPLOTS
# =============================================================================
@app.function(
    image=oncoplot_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 2,
    memory=32768,
    cpu=8,
)
def run_all():
    """Annotate variants with GTF + pysam, then generate all oncoplots."""
    import pandas as pd
    import numpy as np
    import pysam
    import gzip
    import time
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    start = time.time()

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 1: BUILD GENE ANNOTATION FROM GTF
    # ══════════════════════════════════════════════════════════════════════════
    print("=" * 70)
    print("STEP 1: BUILDING GENE ANNOTATION INDEX FROM GENCODE GTF")
    print("=" * 70)

    # Parse GTF to get CDS, UTR, splice site regions per gene
    gene_regions = {}  # chrom -> list of (start, end, gene_name, feature_type)
    gene_cds = {}      # gene_name -> list of (chrom, start, end, strand)

    print(f"Parsing {GTF}...")
    n_lines = 0
    with open(GTF) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            chrom = fields[0]
            feature = fields[2]
            start_pos = int(fields[3])
            end_pos = int(fields[4])
            strand = fields[6]
            attrs = fields[8]

            # Only protein-coding genes
            if 'gene_type "protein_coding"' not in attrs:
                continue

            # Extract gene name
            gene_name = ""
            for attr in attrs.split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name"):
                    gene_name = attr.split('"')[1]
                    break

            if not gene_name:
                continue

            if feature in ("CDS", "exon", "UTR", "start_codon", "stop_codon"):
                if chrom not in gene_regions:
                    gene_regions[chrom] = []
                gene_regions[chrom].append((start_pos, end_pos, gene_name, feature))

                if feature == "CDS":
                    if gene_name not in gene_cds:
                        gene_cds[gene_name] = []
                    gene_cds[gene_name].append((chrom, start_pos, end_pos, strand))

            n_lines += 1

    print(f"  Parsed {n_lines} features for {len(gene_cds)} protein-coding genes")

    # Sort regions for binary search
    for chrom in gene_regions:
        gene_regions[chrom].sort(key=lambda x: x[0])

    # Open reference genome
    ref_fasta = pysam.FastaFile(REF_GENOME)

    # ── Codon table ──
    CODON_TABLE = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
    }

    def rev_comp(seq):
        comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
        return "".join(comp.get(b, 'N') for b in reversed(seq))

    def classify_variant(chrom, pos, ref, alt):
        """Classify a variant using GTF annotation + reference genome."""
        pos = int(pos)

        if chrom not in gene_regions:
            return "", "IGR"

        # Find overlapping features
        hits = []
        for (s, e, gene, feat) in gene_regions[chrom]:
            if s > pos + 100:
                break
            if s <= pos <= e:
                hits.append((gene, feat, s, e))

        if not hits:
            return "", "IGR"

        # Prioritize: CDS > UTR > exon
        cds_hits = [(g, f, s, e) for g, f, s, e in hits if f == "CDS"]
        utr_hits = [(g, f, s, e) for g, f, s, e in hits if f == "UTR"]
        exon_hits = [(g, f, s, e) for g, f, s, e in hits if f == "exon"]

        if cds_hits:
            gene = cds_hits[0][0]
            # It's in CDS - determine consequence
            if len(ref) == 1 and len(alt) == 1:
                # SNP in CDS - check missense vs nonsense vs silent
                try:
                    # Get codon context
                    cds_list = sorted(gene_cds.get(gene, []), key=lambda x: x[1])
                    if not cds_list:
                        return gene, "Missense_Mutation"

                    strand = cds_list[0][3]

                    # Find CDS position
                    cds_offset = 0
                    found = False
                    for (c, cs, ce, st) in cds_list:
                        if c == chrom and cs <= pos <= ce:
                            cds_offset += (pos - cs)
                            found = True
                            break
                        if c == chrom:
                            cds_offset += (ce - cs + 1)

                    if not found:
                        return gene, "Missense_Mutation"

                    codon_pos = cds_offset % 3
                    codon_start = pos - codon_pos

                    ref_codon = ref_fasta.fetch(chrom, codon_start - 1, codon_start + 2).upper()
                    if len(ref_codon) != 3:
                        return gene, "Missense_Mutation"

                    alt_codon = list(ref_codon)
                    alt_codon[codon_pos] = alt
                    alt_codon = "".join(alt_codon)

                    if strand == "-":
                        ref_codon = rev_comp(ref_codon)
                        alt_codon = rev_comp(alt_codon)

                    ref_aa = CODON_TABLE.get(ref_codon, "?")
                    alt_aa = CODON_TABLE.get(alt_codon, "?")

                    if ref_aa == alt_aa:
                        return gene, "Silent"
                    elif alt_aa == "*":
                        return gene, "Nonsense_Mutation"
                    else:
                        return gene, "Missense_Mutation"
                except Exception:
                    return gene, "Missense_Mutation"
            else:
                # Indel in CDS
                indel_len = abs(len(alt) - len(ref))
                if indel_len % 3 == 0:
                    if len(ref) > len(alt):
                        return gene, "In_Frame_Del"
                    else:
                        return gene, "In_Frame_Ins"
                else:
                    return gene, "Frame_Shift"

        elif utr_hits:
            return utr_hits[0][0], "UTR"

        elif exon_hits:
            gene = exon_hits[0][0]
            # Check if near splice site (within 2bp of exon boundary)
            for (g, f, s, e) in exon_hits:
                if abs(pos - s) <= 2 or abs(pos - e) <= 2:
                    return g, "Splice_Site"
            return gene, "Missense_Mutation"  # Exon but not CDS = noncoding exon

        return hits[0][0], "Intron"

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 2: ANNOTATE ALL PATIENT VCFs
    # ══════════════════════════════════════════════════════════════════════════
    print("\n" + "=" * 70)
    print("STEP 2: ANNOTATING SOMATIC VARIANTS")
    print("=" * 70)

    os.makedirs(FIGURE_12A_DIR, exist_ok=True)
    os.makedirs(FIGURE_12B_PRE_DIR, exist_ok=True)
    os.makedirs(FIGURE_12B_POST_DIR, exist_ok=True)

    all_maf_rows = []

    for patient in WES_PATIENTS:
        vcf_path = f"{RESULTS}/{patient}/wes/somatic.filtered.vcf.gz"
        if not os.path.exists(vcf_path):
            print(f"  {patient}: VCF NOT FOUND")
            continue

        print(f"  Annotating {patient}...")
        patient_rows = []

        with gzip.open(vcf_path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.strip().split("\t")
                if len(fields) < 10 or fields[6] != "PASS":
                    continue

                chrom = fields[0]
                pos = fields[1]
                ref = fields[3]
                alt = fields[4].split(",")[0]

                # Get VAF
                vaf = ""
                fmt_keys = fields[8].split(":")
                tumor_vals = fields[9].split(":")
                if "AF" in fmt_keys:
                    try:
                        vaf = tumor_vals[fmt_keys.index("AF")].split(",")[0]
                    except (ValueError, IndexError):
                        pass

                gene, var_class = classify_variant(chrom, int(pos), ref, alt)

                if gene:
                    patient_rows.append({
                        "Hugo_Symbol": gene,
                        "Chromosome": chrom,
                        "Start_Position": pos,
                        "Reference_Allele": ref,
                        "Tumor_Seq_Allele2": alt,
                        "Variant_Classification": var_class,
                        "Variant_Type": "SNP" if len(ref) == 1 and len(alt) == 1 else ("DEL" if len(ref) > len(alt) else "INS"),
                        "Tumor_VAF": vaf,
                        "Patient": patient,
                    })

        df = pd.DataFrame(patient_rows)
        df.to_csv(f"{FIGURE_12A_DIR}/{patient}_annotated.maf", sep="\t", index=False)
        all_maf_rows.extend(patient_rows)

        coding = df[df["Variant_Classification"].isin([
            "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift",
            "In_Frame_Ins", "In_Frame_Del", "Splice_Site",
        ])]
        print(f"    Total: {len(df)}, Coding: {len(coding)}")
        print(f"    {df['Variant_Classification'].value_counts().to_dict()}")

    ref_fasta.close()

    combined_maf = pd.DataFrame(all_maf_rows)
    combined_maf.to_csv(
        f"{FIGURE_12A_DIR}/annotated_variants_all_patients.maf", sep="\t", index=False
    )
    print(f"\nTotal annotated variants: {len(combined_maf)}")

    # ══════════════════════════════════════════════════════════════════════════
    # STEP 3: GENERATE ONCOPLOTS
    # ══════════════════════════════════════════════════════════════════════════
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

    def build_matrix(maf_df, patients, top_n=40):
        coding = maf_df[maf_df["Variant_Classification"].isin(CODING_CLASSES)].copy()
        gene_freq = coding.groupby("Hugo_Symbol")["Patient"].nunique().sort_values(ascending=False)
        top_genes = gene_freq.head(top_n).index.tolist()

        matrix = {}
        for gene in top_genes:
            matrix[gene] = {}
            for p in patients:
                gv = coding[(coding["Hugo_Symbol"] == gene) & (coding["Patient"] == p)]
                if len(gv) == 0:
                    matrix[gene][p] = None
                elif len(gv) > 1:
                    matrix[gene][p] = "Multi_Hit"
                else:
                    matrix[gene][p] = gv.iloc[0]["Variant_Classification"]
        return matrix, top_genes

    def draw_oncoplot(matrix, genes, patients, title, png_path, pdf_path):
        n_genes = len(genes)
        n_patients = len(patients)
        if n_genes == 0 or n_patients == 0:
            print(f"  SKIP: no data for {title}")
            return

        # 4th: X-axis width reduced to 50%
        fig_w = max(5, n_patients * 0.75 + 3)
        fig_h = max(6, n_genes * 0.38 + 3)

        fig, (ax_bar, ax_main) = plt.subplots(
            2, 1, figsize=(fig_w, fig_h),
            gridspec_kw={"height_ratios": [1, max(5, n_genes * 0.32)]},
            sharex=True,
        )
        fig.subplots_adjust(hspace=0.05, right=0.75)  # more room for legend on right

        # Top bar
        plabels = [p.replace("Patient_", "P") for p in patients]
        counts = [sum(1 for g in genes if matrix[g].get(p) is not None) for p in patients]
        ax_bar.bar(range(n_patients), counts, color="#4A90D9", width=0.7, edgecolor="white")
        ax_bar.set_ylabel("# Mutated\nGenes", fontsize=9, fontweight="bold")
        ax_bar.set_xlim(-0.5, n_patients - 0.5)
        for sp in ["top", "right", "bottom"]:
            ax_bar.spines[sp].set_visible(False)
        ax_bar.tick_params(axis="x", length=0)

        # Main grid
        for i, gene in enumerate(genes):
            for j, p in enumerate(patients):
                y = n_genes - i - 1
                ax_main.add_patch(plt.Rectangle(
                    (j - 0.4, y - 0.15), 0.8, 0.3,
                    facecolor="#F0F0F0", edgecolor="white", linewidth=0.5))
                variant = matrix[gene].get(p)
                if variant is not None:
                    color = MUTATION_COLORS.get(variant, "#999999")
                    ax_main.add_patch(plt.Rectangle(
                        (j - 0.35, y - 0.35), 0.7, 0.7,
                        facecolor=color, edgecolor="white", linewidth=0.5))

        ax_main.set_xlim(-0.5, n_patients - 0.5)
        ax_main.set_ylim(-0.5, n_genes - 0.5)
        # 2nd: X-axis labels 15pt
        ax_main.set_xticks(range(n_patients))
        ax_main.set_xticklabels(plabels, fontsize=15, fontweight="bold")
        # 1st: Y-axis gene names 2x bigger
        ax_main.set_yticks(range(n_genes))
        ax_main.set_yticklabels(reversed(genes), fontsize=16, fontstyle="italic")
        for sp in ["top", "right"]:
            ax_main.spines[sp].set_visible(False)

        # 1st: Percentage labels 3x bigger (right side)
        for i, gene in enumerate(genes):
            n_mut = sum(1 for p in patients if matrix[gene].get(p) is not None)
            pct = n_mut / n_patients * 100
            ax_main.text(n_patients - 0.3, n_genes - i - 1, f"{pct:.0f}%",
                         ha="left", va="center", fontsize=10, fontweight="bold", color="#555")

        # 3rd: Legend on right side, vertical, 2x bigger font
        legend_map = {"Missense_Mutation": "Missense", "Nonsense_Mutation": "Nonsense",
                      "Frame_Shift": "Frame Shift", "In_Frame_Ins": "In Frame",
                      "Splice_Site": "Splice Site", "Multi_Hit": "Multi Hit"}
        seen = set()
        patches = []
        for key, label in legend_map.items():
            if label not in seen:
                patches.append(mpatches.Patch(facecolor=MUTATION_COLORS[key], edgecolor="white", label=label))
                seen.add(label)
        fig.legend(handles=patches, loc="center right", ncol=1,
                   fontsize=12, frameon=True, framealpha=0.9,
                   edgecolor="#ddd", bbox_to_anchor=(1.02, 0.45))

        fig.suptitle(title, fontsize=16, fontweight="bold", y=0.98)
        fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
        fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"  Saved: {png_path}")

    # ── Figure 12a: WES mutations ──
    print("\n" + "=" * 70)
    print("FIGURE 12a: WES Somatic Mutations Oncoplot")
    print("=" * 70)

    matrix_12a, genes_12a = build_matrix(combined_maf, WES_PATIENTS, top_n=40)
    rows = [{"Gene": g, **{p: matrix_12a[g].get(p, "") for p in WES_PATIENTS}} for g in genes_12a]
    pd.DataFrame(rows).to_csv(f"{FIGURE_12A_DIR}/mutation_matrix.tsv", sep="\t", index=False)

    draw_oncoplot(matrix_12a, genes_12a, WES_PATIENTS,
                  "Mutations found in WES data",
                  f"{FIGURE_12A_DIR}/oncoplot_WES_mutations_V3.png",
                  f"{FIGURE_12A_DIR}/oncoplot_WES_mutations_V3.pdf")

    # ── Figure 12b: RNA-confirmed ──
    rna_patients_list = [p for p in WES_PATIENTS if p in RNA_PATIENTS]

    for tp, fig_dir, label in [("pre", FIGURE_12B_PRE_DIR, "Pre-treatment"),
                                ("post", FIGURE_12B_POST_DIR, "Post-treatment")]:
        print(f"\n{'='*70}")
        print(f"FIGURE 12b ({label}): RNA-seq Confirmed Mutations")
        print(f"{'='*70}")

        confirmed_dfs = []
        for patient in rna_patients_list:
            num = patient.replace("Patient_", "")
            if tp == "pre":
                vpath = f"{RESULTS}/WES_BulKrna Intergrate/WEs data_pre bulk_patient_{num}/variant_expression.tsv"
            else:
                vpath = f"{RESULTS}/WES_BulKrna Intergrate/WEs data_post bul_patient_{num}/variant_expression.tsv"

            if not os.path.exists(vpath):
                print(f"  {patient}: variant_expression.tsv NOT FOUND")
                continue

            vdf = pd.read_csv(vpath, sep="\t")
            confirmed = vdf[vdf["variant_in_rna"] == "Y"].copy()
            confirmed["pos_key"] = confirmed["chrom"] + ":" + confirmed["pos"].astype(str)

            pmaf = combined_maf[combined_maf["Patient"] == patient].copy()
            pmaf["pos_key"] = pmaf["Chromosome"] + ":" + pmaf["Start_Position"].astype(str)

            merged = confirmed.merge(
                pmaf[["pos_key", "Hugo_Symbol", "Variant_Classification", "Patient"]],
                on="pos_key", how="inner")
            confirmed_dfs.append(merged)
            print(f"  {patient}: {len(confirmed)} RNA-confirmed, {len(merged)} annotated")

        if confirmed_dfs:
            conf_maf = pd.concat(confirmed_dfs, ignore_index=True)
            matrix_b, genes_b = build_matrix(conf_maf, rna_patients_list, top_n=40)
            rows = [{"Gene": g, **{p: matrix_b[g].get(p, "") for p in rna_patients_list}} for g in genes_b]
            pd.DataFrame(rows).to_csv(f"{fig_dir}/confirmed_mutation_matrix_{tp}.tsv", sep="\t", index=False)

            draw_oncoplot(matrix_b, genes_b, rna_patients_list,
                          f"Mutations found in WES data, confirmed by {label} RNA-seq",
                          f"{fig_dir}/oncoplot_RNA_confirmed_{tp}_V3.png",
                          f"{fig_dir}/oncoplot_RNA_confirmed_{tp}_V3.pdf")

    results_volume.commit()

    elapsed = (time.time() - start) / 60
    print(f"\n{'='*70}")
    print(f"ALL COMPLETE in {elapsed:.1f} minutes")
    print(f"{'='*70}")

    return {"status": "success", "elapsed_min": round(elapsed, 1)}


@app.local_entrypoint()
def main():
    result = run_all.remote()
    print(f"Result: {result}")
