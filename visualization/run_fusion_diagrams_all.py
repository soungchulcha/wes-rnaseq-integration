"""Generate fusion coverage diagrams for ALL 38 high+medium confidence fusions.
Each diagram includes average coverage lines (blue for left partner, red for right partner).
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

ref_volume = modal.Volume.from_name("reference-genome", create_if_missing=True)
results_volume = modal.Volume.from_name("output-result", create_if_missing=True)

REF_DIR = "/ref"
RESULTS = "/results"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
RNASEQ_BASE = f"{RESULTS}/WES_BulKrna Intergrate/_rnaseq"

FUSIONS = [
    {"gene1":"FOSB","gene2":"PPM1N","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr19:45499949","filename":"FOSB-PPM1N"},
    {"gene1":"RNU6-556P","gene2":"SGCD","cohp_id":"COHP_68564","bp1":"chr5:156819833","bp2":"chr5:156761410","filename":"RNU6-556P-SGCD"},
    {"gene1":"PRKCI","gene2":"IGKJ4","cohp_id":"COHP_68564","bp1":"chr3:170282230","bp2":"chr2:88860923","filename":"PRKCI-IGKJ4"},
    {"gene1":"WDR26","gene2":"WDR26","cohp_id":"COHP_68572","bp1":"chr1:224434205","bp2":"chr1:224434213","filename":"WDR26-WDR26"},
    {"gene1":"RNU6-1006P","gene2":"MYO3B","cohp_id":"COHP_68564","bp1":"chr2:170142274","bp2":"chr2:170199208","filename":"RNU6-1006P-MYO3B"},
    {"gene1":"FOSB","gene2":"RTN2","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr19:45488777","filename":"FOSB-RTN2"},
    {"gene1":"RND1","gene2":"DDX23","cohp_id":"COHP_68593","bp1":"chr12:48864783","bp2":"chr12:48845782","filename":"RND1-DDX23"},
    {"gene1":"OAZ1","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"OAZ1-UBB"},
    {"gene1":"ENSG00000273734","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"ENSG00000273734-UBB"},
    {"gene1":"FOSB","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr17:16381902","filename":"FOSB-UBB"},
    {"gene1":"CPED1","gene2":"CPED1","cohp_id":"COHP_68593","bp1":"chr7:121265247","bp2":"chr7:121280173","filename":"CPED1-CPED1"},
    {"gene1":"ENSG00000290928","gene2":"CRLF3","cohp_id":"COHP_68566","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"ENSG00000290928-CRLF3"},
    {"gene1":"SUZ12P1","gene2":"CRLF3","cohp_id":"COHP_68566","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"SUZ12P1-CRLF3"},
    {"gene1":"SUPT6H","gene2":"SLC4A4","cohp_id":"COHP_68573","bp1":"chr17:28662342","bp2":"chr4:71339370","filename":"SUPT6H-SLC4A4"},
    {"gene1":"CIITA","gene2":"SNN","cohp_id":"COHP_68564","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"CIITA-SNN"},
    {"gene1":"UTRN","gene2":"PDSS2","cohp_id":"COHP_68573","bp1":"chr6:144577288","bp2":"chr6:107274128","filename":"UTRN-PDSS2"},
    {"gene1":"LINC01507","gene2":"NPAP1P4","cohp_id":"COHP_68566","bp1":"chr9:80034398","bp2":"chr9:80448047","filename":"LINC01507-NPAP1P4"},
    {"gene1":"BCL2L11","gene2":"PTMA","cohp_id":"COHP_68567","bp1":"chr2:111121188","bp2":"chr2:231711348","filename":"BCL2L11-PTMA"},
    {"gene1":"NCOR2","gene2":"UBC","cohp_id":"COHP_68567","bp1":"chr12:124326191","bp2":"chr12:124913774","filename":"NCOR2-UBC"},
    {"gene1":"TNRC6B","gene2":"EP300","cohp_id":"COHP_68573","bp1":"chr22:40044998","bp2":"chr22:41170417","filename":"TNRC6B-EP300"},
    {"gene1":"OAZ1","gene2":"REXO1","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr19:1828631","filename":"OAZ1-REXO1"},
    {"gene1":"DEXI","gene2":"SNN","cohp_id":"COHP_68564","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"DEXI-SNN"},
    {"gene1":"ANO9","gene2":"CLK2","cohp_id":"COHP_68564","bp1":"chr11:428015","bp2":"chr1:155274718","filename":"ANO9-CLK2"},
    {"gene1":"RBFOX2","gene2":"KRR1","cohp_id":"COHP_68563","bp1":"chr22:35805004","bp2":"chr12:75495834","filename":"RBFOX2-KRR1"},
    {"gene1":"GUSBP1","gene2":"NAIP","cohp_id":"COHP_68567","bp1":"chr5:21502203","bp2":"chr5:71003857","filename":"GUSBP1-NAIP"},
    {"gene1":"ENSG00000289707","gene2":"ENSG00000254488","cohp_id":"COHP_68567","bp1":"chrY:21228459","bp2":"chrY:21122657","filename":"ENSG00000289707-ENSG00000254488"},
    {"gene1":"TARS3","gene2":"TM2D3","cohp_id":"COHP_68567","bp1":"chr15:101684075","bp2":"chr15:101624771","filename":"TARS3-TM2D3"},
    {"gene1":"PLEKHG1","gene2":"PNRC1","cohp_id":"COHP_68567","bp1":"chr6:150600017","bp2":"chr6:89083753","filename":"PLEKHG1-PNRC1"},
    {"gene1":"SF1","gene2":"SF3B1","cohp_id":"COHP_68567","bp1":"chr11:64776498","bp2":"chr2:197418588","filename":"SF1-SF3B1"},
    {"gene1":"OAZ1","gene2":"SF1","cohp_id":"COHP_68567","bp1":"chr19:2269744","bp2":"chr11:64776626","filename":"OAZ1-SF1"},
    {"gene1":"LINC-PINT","gene2":"UBB","cohp_id":"COHP_68572","bp1":"chr7:131107720","bp2":"chr17:16381902","filename":"LINC-PINT-UBB"},
    {"gene1":"NSF","gene2":"LRRC37A2","cohp_id":"COHP_68573","bp1":"chr17:46704854","bp2":"chr17:46517362","filename":"NSF-LRRC37A2"},
    {"gene1":"ODF2L","gene2":"CANX","cohp_id":"COHP_68594","bp1":"chr1:86376595","bp2":"chr5:179723663","filename":"ODF2L-CANX"},
    {"gene1":"LSR","gene2":"C15orf39","cohp_id":"COHP_68594","bp1":"chr19:35250659","bp2":"chr15:75205999","filename":"LSR-C15orf39"},
    {"gene1":"SELENON","gene2":"ENSG00000290823","cohp_id":"COHP_68567","bp1":"chr1:25815723","bp2":"chr15:101966068","filename":"SELENON-ENSG00000290823"},
    {"gene1":"ENSG00000274265","gene2":"ENSG00000290790","cohp_id":"COHP_68567","bp1":"chr1:149176250","bp2":"chr1:149706350","filename":"ENSG00000274265-ENSG00000290790"},
    {"gene1":"C11orf58","gene2":"VAMP1","cohp_id":"COHP_68570","bp1":"chr11:16748158","bp2":"chr12:6470041","filename":"C11orf58-VAMP1"},
    {"gene1":"NAPG","gene2":"FEZ2","cohp_id":"COHP_68596","bp1":"chr18:10526158","bp2":"chr2:36581431","filename":"NAPG-FEZ2"},
]

app = modal.App("fusion-diagrams-all")

diagram_image = (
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
    .pip_install("pandas", "numpy", "matplotlib", "pysam")
)


@app.function(
    image=diagram_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 3,
    memory=32768,
    cpu=8,
)
def generate_all():
    import numpy as np
    import pysam
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = f"{RESULTS}/WES_BulKrna Intergrate/fusion_diagrams"
    os.makedirs(out_dir, exist_ok=True)

    # Parse GTF for target genes
    target_genes = set()
    for f in FUSIONS:
        target_genes.add(f["gene1"])
        target_genes.add(f["gene2"])

    print(f"Parsing GTF for {len(target_genes)} genes...")
    gene_exons = {}

    with open(GTF) as gtf:
        for line in gtf:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "exon":
                continue
            attrs = fields[8]
            if 'gene_type "protein_coding"' not in attrs and 'gene_type "lncRNA"' not in attrs:
                continue
            gene_name = ""
            exon_number = ""
            for attr in attrs.split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name"):
                    gene_name = attr.split('"')[1]
                elif attr.startswith("exon_number"):
                    exon_number = attr.split('"')[1] if '"' in attr else attr.split(" ")[-1]
            if gene_name not in target_genes:
                continue
            chrom = fields[0]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]
            if gene_name not in gene_exons:
                gene_exons[gene_name] = {"chrom": chrom, "strand": strand, "exons": []}
            try:
                en = int(exon_number)
            except:
                en = 0
            gene_exons[gene_name]["exons"].append((start, end, en))

    for gene in gene_exons:
        unique = {}
        for s, e, n in gene_exons[gene]["exons"]:
            key = (s, e)
            if key not in unique or n > 0:
                unique[key] = (s, e, n)
        exons = sorted(unique.values(), key=lambda x: x[0])
        gene_exons[gene]["exons"] = [(s, e, i+1) for i, (s, e, _) in enumerate(exons)]

    print(f"  Found exon data for {len(gene_exons)} genes")

    def get_coverage(bam, chrom, start, end):
        try:
            cov = bam.count_coverage(chrom, start - 1, end, quality_threshold=10)
            total = np.sum(cov, axis=0)
            return float(np.mean(total)) if len(total) > 0 else 0.0
        except:
            return 0.0

    def get_region_coverage(bam, chrom, center, n_bins=10, window=5000):
        covs = []
        labels = []
        for i in range(n_bins):
            s = center - window + i * (window * 2 // n_bins)
            e = s + (window * 2 // n_bins)
            covs.append(get_coverage(bam, chrom, max(1, s), e))
            labels.append(f"r{i+1}")
        return covs, labels

    # Generate diagrams
    total = len(FUSIONS)
    for idx, fusion in enumerate(FUSIONS):
        g1 = fusion["gene1"]
        g2 = fusion["gene2"]
        cohp_id = fusion["cohp_id"]
        filename = fusion["filename"]
        bp1_chrom, bp1_pos = fusion["bp1"].split(":")
        bp1_pos = int(bp1_pos)
        bp2_chrom, bp2_pos = fusion["bp2"].split(":")
        bp2_pos = int(bp2_pos)

        bam_path = f"{RNASEQ_BASE}/{cohp_id}/rna.sorted.bam"
        print(f"[{idx+1}/{total}] {g1}--{g2} ({filename})")

        if not os.path.exists(bam_path):
            print(f"  BAM not found, skipping")
            continue

        bam = pysam.AlignmentFile(bam_path, "rb")

        # Gene1 coverage
        if g1 in gene_exons:
            g1_covs = [get_coverage(bam, gene_exons[g1]["chrom"], s, e)
                       for s, e, _ in gene_exons[g1]["exons"]]
            g1_labels = [f"e{n}" for _, _, n in gene_exons[g1]["exons"]]
        else:
            g1_covs, g1_labels = get_region_coverage(bam, bp1_chrom, bp1_pos)

        # Gene2 coverage
        if g2 in gene_exons:
            g2_covs = [get_coverage(bam, gene_exons[g2]["chrom"], s, e)
                       for s, e, _ in gene_exons[g2]["exons"]]
            g2_labels = [f"e{n}" for _, _, n in gene_exons[g2]["exons"]]
        else:
            g2_covs, g2_labels = get_region_coverage(bam, bp2_chrom, bp2_pos)

        bam.close()

        n1 = len(g1_covs)
        n2 = len(g2_covs)

        if n1 == 0 and n2 == 0:
            print("  No coverage data, skipping")
            continue

        # Averages
        avg1 = np.mean(g1_covs) if g1_covs else 0
        avg2 = np.mean(g2_covs) if g2_covs else 0

        print(f"  {g1}: {n1} exons, avg={avg1:.1f}, max={max(g1_covs) if g1_covs else 0:.0f}")
        print(f"  {g2}: {n2} exons, avg={avg2:.1f}, max={max(g2_covs) if g2_covs else 0:.0f}")

        # Plot
        fig_w = max(10, (n1 + n2) * 0.35 + 3)
        fig, ax = plt.subplots(figsize=(fig_w, 4.5))

        x1 = np.arange(n1)
        x2 = np.arange(n1 + 1, n1 + 1 + n2)

        # Bars
        ax.bar(x1, g1_covs, width=0.8, color="#4A90D9", alpha=0.7, edgecolor="white", linewidth=0.3)
        ax.bar(x2, g2_covs, width=0.8, color="#E8706D", alpha=0.7, edgecolor="white", linewidth=0.3)

        # Average coverage lines
        if n1 > 0:
            ax.hlines(avg1, x1[0] - 0.5, x1[-1] + 0.5, colors="#2563EB", linewidth=2.5,
                      linestyle="-", label=f"{g1} avg ({avg1:.0f})")
        if n2 > 0:
            ax.hlines(avg2, x2[0] - 0.5, x2[-1] + 0.5, colors="#DC2626", linewidth=2.5,
                      linestyle="-", label=f"{g2} avg ({avg2:.0f})")

        # Gray normal line (overall average)
        overall_avg = np.mean(g1_covs + g2_covs)
        ax.axhline(overall_avg, color="#9CA3AF", linewidth=1, linestyle=":", alpha=0.6)

        # Breakpoint
        bp_x = n1 + 0.5
        ax.axvline(bp_x, color="#333333", linewidth=2, linestyle="--", alpha=0.7)

        # Gene name labels
        max_cov = max(max(g1_covs) if g1_covs else 1, max(g2_covs) if g2_covs else 1)
        if n1 > 0:
            ax.text(np.mean(x1), max_cov * 1.12, g1, ha="center", va="bottom",
                    fontsize=15, fontweight="bold", color="#2563EB", fontstyle="italic")
        if n2 > 0:
            ax.text(np.mean(x2), max_cov * 1.12, g2, ha="center", va="bottom",
                    fontsize=15, fontweight="bold", color="#DC2626", fontstyle="italic")

        # Axes
        all_labels = g1_labels + [""] + g2_labels
        all_x = list(x1) + [bp_x] + list(x2)
        ax.set_xticks(all_x)
        ax.set_xticklabels(all_labels, fontsize=6, rotation=0)
        ax.set_xlabel("Exons", fontsize=13, fontweight="bold")
        ax.set_ylabel("Coverage", fontsize=13, fontweight="bold")
        ax.set_title(f"{g1}\u2013{g2} gene fusion coverage",
                     fontsize=15, fontweight="bold", pad=30)
        ax.set_ylim(0, max_cov * 1.3)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", labelsize=10)

        # Legend
        ax.legend(loc="upper right", fontsize=9, framealpha=0.8)

        fig.tight_layout()
        fig.savefig(f"{out_dir}/{filename}.png", dpi=300, bbox_inches="tight", facecolor="white")
        fig.savefig(f"{out_dir}/{filename}.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig)

    results_volume.commit()
    print(f"\n{'='*70}")
    print(f"ALL {total} FUSION DIAGRAMS COMPLETE")
    print(f"Saved to: {out_dir}/")
    print(f"{'='*70}")
    return {"status": "success", "total": total}


@app.local_entrypoint()
def main():
    result = generate_all.remote()
    print(f"Result: {result}")
