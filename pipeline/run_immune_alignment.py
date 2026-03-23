"""Align 6 immune RNA-seq samples with STAR, then regenerate all 38 fusion
diagrams using immune coverage as the normal baseline (gray line).
"""
import modal, os, sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

prepost_rna_volume = modal.Volume.from_name("pre-post-lpl-bulk-rna", create_if_missing=True)
ref_volume = modal.Volume.from_name("reference-genome", create_if_missing=True)
results_volume = modal.Volume.from_name("output-result", create_if_missing=True)

RNA_DATA = "/rna"
REF_DIR = "/ref"
RESULTS = "/results"
STAR_GENOME_DIR = f"{REF_DIR}/star_index"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
RNASEQ_BASE = f"{RESULTS}/WES_BulKrna Intergrate/_rnaseq"

IMM_SAMPLES = {
    "Patient_1": "COHP_68595",
    "Patient_2": "COHP_68565",
    "Patient_3": "COHP_68568",
    "Patient_4": "COHP_68571",
    "Patient_8": "COHP_68598",
    "Patient_9": "COHP_68574",
}

# Fusion list with patient info for diagram regeneration
FUSIONS = [
    {"gene1":"FOSB","gene2":"PPM1N","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr19:45499949","filename":"FOSB-PPM1N"},
    {"gene1":"RNU6-556P","gene2":"SGCD","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr5:156819833","bp2":"chr5:156761410","filename":"RNU6-556P-SGCD"},
    {"gene1":"PRKCI","gene2":"IGKJ4","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr3:170282230","bp2":"chr2:88860923","filename":"PRKCI-IGKJ4"},
    {"gene1":"WDR26","gene2":"WDR26","cohp_id":"COHP_68572","patient":"Patient_9","bp1":"chr1:224434205","bp2":"chr1:224434213","filename":"WDR26-WDR26"},
    {"gene1":"RNU6-1006P","gene2":"MYO3B","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr2:170142274","bp2":"chr2:170199208","filename":"RNU6-1006P-MYO3B"},
    {"gene1":"FOSB","gene2":"RTN2","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr19:45488777","filename":"FOSB-RTN2"},
    {"gene1":"RND1","gene2":"DDX23","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr12:48864783","bp2":"chr12:48845782","filename":"RND1-DDX23"},
    {"gene1":"OAZ1","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"OAZ1-UBB"},
    {"gene1":"ENSG00000273734","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"ENSG00000273734-UBB"},
    {"gene1":"FOSB","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr17:16381902","filename":"FOSB-UBB"},
    {"gene1":"CPED1","gene2":"CPED1","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr7:121265247","bp2":"chr7:121280173","filename":"CPED1-CPED1"},
    {"gene1":"ENSG00000290928","gene2":"CRLF3","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"ENSG00000290928-CRLF3"},
    {"gene1":"SUZ12P1","gene2":"CRLF3","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"SUZ12P1-CRLF3"},
    {"gene1":"SUPT6H","gene2":"SLC4A4","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr17:28662342","bp2":"chr4:71339370","filename":"SUPT6H-SLC4A4"},
    {"gene1":"CIITA","gene2":"SNN","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"CIITA-SNN"},
    {"gene1":"UTRN","gene2":"PDSS2","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr6:144577288","bp2":"chr6:107274128","filename":"UTRN-PDSS2"},
    {"gene1":"LINC01507","gene2":"NPAP1P4","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr9:80034398","bp2":"chr9:80448047","filename":"LINC01507-NPAP1P4"},
    {"gene1":"BCL2L11","gene2":"PTMA","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr2:111121188","bp2":"chr2:231711348","filename":"BCL2L11-PTMA"},
    {"gene1":"NCOR2","gene2":"UBC","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr12:124326191","bp2":"chr12:124913774","filename":"NCOR2-UBC"},
    {"gene1":"TNRC6B","gene2":"EP300","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr22:40044998","bp2":"chr22:41170417","filename":"TNRC6B-EP300"},
    {"gene1":"OAZ1","gene2":"REXO1","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr19:1828631","filename":"OAZ1-REXO1"},
    {"gene1":"DEXI","gene2":"SNN","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"DEXI-SNN"},
    {"gene1":"ANO9","gene2":"CLK2","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr11:428015","bp2":"chr1:155274718","filename":"ANO9-CLK2"},
    {"gene1":"RBFOX2","gene2":"KRR1","cohp_id":"COHP_68563","patient":"Patient_2","bp1":"chr22:35805004","bp2":"chr12:75495834","filename":"RBFOX2-KRR1"},
    {"gene1":"GUSBP1","gene2":"NAIP","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr5:21502203","bp2":"chr5:71003857","filename":"GUSBP1-NAIP"},
    {"gene1":"ENSG00000289707","gene2":"ENSG00000254488","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chrY:21228459","bp2":"chrY:21122657","filename":"ENSG00000289707-ENSG00000254488"},
    {"gene1":"TARS3","gene2":"TM2D3","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr15:101684075","bp2":"chr15:101624771","filename":"TARS3-TM2D3"},
    {"gene1":"PLEKHG1","gene2":"PNRC1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr6:150600017","bp2":"chr6:89083753","filename":"PLEKHG1-PNRC1"},
    {"gene1":"SF1","gene2":"SF3B1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr11:64776498","bp2":"chr2:197418588","filename":"SF1-SF3B1"},
    {"gene1":"OAZ1","gene2":"SF1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr19:2269744","bp2":"chr11:64776626","filename":"OAZ1-SF1"},
    {"gene1":"LINC-PINT","gene2":"UBB","cohp_id":"COHP_68572","patient":"Patient_9","bp1":"chr7:131107720","bp2":"chr17:16381902","filename":"LINC-PINT-UBB"},
    {"gene1":"NSF","gene2":"LRRC37A2","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr17:46704854","bp2":"chr17:46517362","filename":"NSF-LRRC37A2"},
    {"gene1":"ODF2L","gene2":"CANX","cohp_id":"COHP_68594","patient":"Patient_1","bp1":"chr1:86376595","bp2":"chr5:179723663","filename":"ODF2L-CANX"},
    {"gene1":"LSR","gene2":"C15orf39","cohp_id":"COHP_68594","patient":"Patient_1","bp1":"chr19:35250659","bp2":"chr15:75205999","filename":"LSR-C15orf39"},
    {"gene1":"SELENON","gene2":"ENSG00000290823","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr1:25815723","bp2":"chr15:101966068","filename":"SELENON-ENSG00000290823"},
    {"gene1":"ENSG00000274265","gene2":"ENSG00000290790","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr1:149176250","bp2":"chr1:149706350","filename":"ENSG00000274265-ENSG00000290790"},
    {"gene1":"C11orf58","gene2":"VAMP1","cohp_id":"COHP_68570","patient":"Patient_4","bp1":"chr11:16748158","bp2":"chr12:6470041","filename":"C11orf58-VAMP1"},
    {"gene1":"NAPG","gene2":"FEZ2","cohp_id":"COHP_68596","patient":"Patient_8","bp1":"chr18:10526158","bp2":"chr2:36581431","filename":"NAPG-FEZ2"},
]

app = modal.App("immune-align-and-diagrams")

rnaseq_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget","build-essential","zlib1g-dev","libbz2-dev","liblzma-dev","libcurl4-openssl-dev","libncurses-dev")
    .run_commands(
        "wget -q https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz",
        "tar xzf 2.7.11b.tar.gz",
        "cp STAR-2.7.11b/bin/Linux_x86_64_static/STAR /usr/local/bin/",
        "rm -rf STAR-2.7.11b 2.7.11b.tar.gz",
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("pandas","numpy","matplotlib","pysam")
)


# =============================================================================
# STEP 1: STAR ALIGNMENT FOR IMMUNE SAMPLES
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={RNA_DATA: prepost_rna_volume, REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 8, memory=65536, cpu=16,
)
def align_immune(cohp_id: str):
    import subprocess, time, glob, shutil

    out_dir = f"{RNASEQ_BASE}/{cohp_id}"
    os.makedirs(out_dir, exist_ok=True)
    final_bam = f"{out_dir}/rna.sorted.bam"

    if os.path.exists(final_bam) and os.path.getsize(final_bam) > 1024:
        size_gb = os.path.getsize(final_bam) / 1024**3
        print(f"SKIP: {final_bam} already exists ({size_gb:.2f} GB)")
        return {"status": "skipped", "size_gb": round(size_gb, 2)}

    r1_files = glob.glob(f"{RNA_DATA}/{cohp_id}/{cohp_id}*_R1_001.fastq.gz")
    r2_files = glob.glob(f"{RNA_DATA}/{cohp_id}/{cohp_id}*_R2_001.fastq.gz")
    if not r1_files:
        r1_files = glob.glob(f"{RNA_DATA}/**/{cohp_id}*_R1_*.fastq.gz", recursive=True)
        r2_files = glob.glob(f"{RNA_DATA}/**/{cohp_id}*_R2_*.fastq.gz", recursive=True)
    if not r1_files:
        return {"status": "error", "reason": f"FASTQ not found for {cohp_id}"}

    r1, r2 = sorted(r1_files)[0], sorted(r2_files)[0] if r2_files else None

    print(f"STAR ALIGNMENT: {cohp_id}")
    print(f"  R1: {r1} ({os.path.getsize(r1)/1024**3:.2f} GB)")
    if r2: print(f"  R2: {r2} ({os.path.getsize(r2)/1024**3:.2f} GB)")

    start = time.time()
    pass2_dir = f"{out_dir}/_star"
    os.makedirs(pass2_dir, exist_ok=True)

    cmd = ["STAR","--runThreadN","16","--genomeDir",STAR_GENOME_DIR,"--readFilesIn",r1]
    if r2: cmd.append(r2)
    cmd += ["--readFilesCommand","zcat","--outSAMtype","BAM","SortedByCoordinate",
            "--outSAMattributes","NH","HI","AS","NM","MD","--outSAMunmapped","Within",
            "--quantMode","GeneCounts","--sjdbGTFfile",GTF,
            "--outFileNamePrefix",f"{pass2_dir}/",
            "--limitBAMsortRAM",str(int(65536*0.8*1024*1024)),
            "--twopassMode","Basic"]

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        return {"status": "error", "step": "star", "stderr": result.stderr[:500]}

    star_bam = f"{pass2_dir}/Aligned.sortedByCoord.out.bam"
    if not os.path.exists(star_bam):
        return {"status": "error", "reason": "BAM missing"}

    os.rename(star_bam, final_bam)
    subprocess.run(["samtools","index",final_bam])

    final_log = f"{pass2_dir}/Log.final.out"
    if os.path.exists(final_log):
        shutil.copy2(final_log, f"{out_dir}/star_log_final.txt")
        with open(final_log) as f: print(f.read())

    shutil.rmtree(pass2_dir, ignore_errors=True)
    elapsed = (time.time() - start) / 60
    size_gb = os.path.getsize(final_bam) / 1024**3

    print(f"Done in {elapsed:.1f} min, BAM: {size_gb:.2f} GB")
    results_volume.commit()
    return {"status": "success", "size_gb": round(size_gb, 2), "elapsed_min": round(elapsed, 1)}


# =============================================================================
# STEP 2: REGENERATE ALL FUSION DIAGRAMS WITH NORMAL BASELINE
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 2, memory=32768, cpu=8,
)
def regenerate_diagrams():
    import numpy as np
    import pysam
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = f"{RESULTS}/WES_BulKrna Intergrate/fusion_diagrams"
    os.makedirs(out_dir, exist_ok=True)

    # Parse GTF
    target_genes = set()
    for f in FUSIONS:
        target_genes.add(f["gene1"])
        target_genes.add(f["gene2"])

    print("Parsing GTF...")
    gene_exons = {}
    with open(GTF) as gtf:
        for line in gtf:
            if line.startswith("#"): continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "exon": continue
            attrs = fields[8]
            if 'gene_type "protein_coding"' not in attrs and 'gene_type "lncRNA"' not in attrs:
                continue
            gn, en = "", ""
            for a in attrs.split(";"):
                a = a.strip()
                if a.startswith("gene_name"): gn = a.split('"')[1]
                elif a.startswith("exon_number"): en = a.split('"')[1] if '"' in a else a.split()[-1]
            if gn not in target_genes: continue
            chrom = fields[0]
            s, e = int(fields[3]), int(fields[4])
            if gn not in gene_exons:
                gene_exons[gn] = {"chrom": chrom, "exons": []}
            try: en = int(en)
            except: en = 0
            gene_exons[gn]["exons"].append((s, e, en))

    for g in gene_exons:
        unique = {}
        for s, e, n in gene_exons[g]["exons"]:
            if (s,e) not in unique or n > 0: unique[(s,e)] = (s,e,n)
        gene_exons[g]["exons"] = [(s,e,i+1) for i,(s,e,_) in enumerate(sorted(unique.values()))]

    print(f"  {len(gene_exons)} genes parsed")

    def get_cov(bam, chrom, start, end):
        try:
            c = bam.count_coverage(chrom, start-1, end, quality_threshold=10)
            return float(np.mean(np.sum(c, axis=0)))
        except: return 0.0

    def get_region_cov(bam, chrom, center, n_bins=10, window=5000):
        covs, labels = [], []
        for i in range(n_bins):
            s = center - window + i * (window * 2 // n_bins)
            e = s + (window * 2 // n_bins)
            covs.append(get_cov(bam, chrom, max(1, s), e))
            labels.append(f"r{i+1}")
        return covs, labels

    def get_gene_covs(bam, gene, bp_chrom, bp_pos):
        if gene in gene_exons:
            covs = [get_cov(bam, gene_exons[gene]["chrom"], s, e) for s,e,_ in gene_exons[gene]["exons"]]
            labels = [str(n) for _,_,n in gene_exons[gene]["exons"]]
            return covs, labels
        else:
            return get_region_cov(bam, bp_chrom, bp_pos)

    # Generate each diagram
    total = len(FUSIONS)
    for idx, fusion in enumerate(FUSIONS):
        g1, g2 = fusion["gene1"], fusion["gene2"]
        cohp_id = fusion["cohp_id"]
        patient = fusion["patient"]
        filename = fusion["filename"]
        bp1_chrom, bp1_pos = fusion["bp1"].split(":"); bp1_pos = int(bp1_pos)
        bp2_chrom, bp2_pos = fusion["bp2"].split(":"); bp2_pos = int(bp2_pos)

        # Get chromosome numbers
        chr1_num = bp1_chrom.replace("chr","")
        chr2_num = bp2_chrom.replace("chr","")

        tumor_bam_path = f"{RNASEQ_BASE}/{cohp_id}/rna.sorted.bam"
        imm_cohp = IMM_SAMPLES.get(patient, "")
        imm_bam_path = f"{RNASEQ_BASE}/{imm_cohp}/rna.sorted.bam" if imm_cohp else ""

        print(f"[{idx+1}/{total}] {g1}--{g2} ({filename}), normal={imm_cohp}")

        if not os.path.exists(tumor_bam_path):
            print("  Tumor BAM not found, skipping")
            continue

        tumor_bam = pysam.AlignmentFile(tumor_bam_path, "rb")
        g1_covs, g1_labels = get_gene_covs(tumor_bam, g1, bp1_chrom, bp1_pos)
        g2_covs, g2_labels = get_gene_covs(tumor_bam, g2, bp2_chrom, bp2_pos)
        tumor_bam.close()

        # Normal (immune) coverage
        norm_g1_avg, norm_g2_avg = 0, 0
        has_normal = False
        if imm_bam_path and os.path.exists(imm_bam_path):
            has_normal = True
            imm_bam = pysam.AlignmentFile(imm_bam_path, "rb")
            norm_g1_covs, _ = get_gene_covs(imm_bam, g1, bp1_chrom, bp1_pos)
            norm_g2_covs, _ = get_gene_covs(imm_bam, g2, bp2_chrom, bp2_pos)
            imm_bam.close()
            norm_g1_avg = np.mean(norm_g1_covs) if norm_g1_covs else 0
            norm_g2_avg = np.mean(norm_g2_covs) if norm_g2_covs else 0
            normal_avg = np.mean(norm_g1_covs + norm_g2_covs)
            print(f"  Normal coverage: {g1}={norm_g1_avg:.0f}, {g2}={norm_g2_avg:.0f}")
        else:
            normal_avg = np.mean(g1_covs + g2_covs)
            print(f"  No immune BAM, using overall avg as fallback")

        n1, n2 = len(g1_covs), len(g2_covs)
        if n1 == 0 and n2 == 0:
            print("  No data, skipping"); continue

        avg1 = np.mean(g1_covs) if g1_covs else 0
        avg2 = np.mean(g2_covs) if g2_covs else 0
        max_cov = max(max(g1_covs) if g1_covs else 1, max(g2_covs) if g2_covs else 1)

        # Plot (V2 style: 50% width, box axes, chr numbers, no legend box)
        fig_w = max(6, (n1 + n2) * 0.18 + 2)
        fig, ax = plt.subplots(figsize=(fig_w, 4.5))

        x1 = np.arange(n1)
        x2 = np.arange(n1 + 1, n1 + 1 + n2)
        bp_x = n1 + 0.5

        # Bars
        ax.bar(x1, g1_covs, width=0.8, color="#4A90D9", alpha=0.75, edgecolor="white", linewidth=0.3)
        ax.bar(x2, g2_covs, width=0.8, color="#E8706D", alpha=0.75, edgecolor="white", linewidth=0.3)

        # Average coverage lines (tumor)
        if n1 > 0:
            ax.hlines(avg1, x1[0]-0.5, x1[-1]+0.5, colors="#2563EB", linewidth=2.5, linestyle="-")
        if n2 > 0:
            ax.hlines(avg2, x2[0]-0.5, x2[-1]+0.5, colors="#DC2626", linewidth=2.5, linestyle="-")

        # Normal (immune) baseline - gray line
        if has_normal:
            # Draw separate normal lines for each gene
            if n1 > 0:
                ax.hlines(norm_g1_avg, x1[0]-0.5, x1[-1]+0.5, colors="#9CA3AF", linewidth=1.5, linestyle="-", alpha=0.7)
            if n2 > 0:
                ax.hlines(norm_g2_avg, x2[0]-0.5, x2[-1]+0.5, colors="#9CA3AF", linewidth=1.5, linestyle="-", alpha=0.7)
        else:
            ax.axhline(normal_avg, color="#9CA3AF", linewidth=1, linestyle=":", alpha=0.5)

        # Breakpoint
        ax.axvline(bp_x, color="#333333", linewidth=2, linestyle="--", alpha=0.7)

        # Gene names
        if n1 > 0:
            ax.text(np.mean(x1), max_cov*1.15, g1, ha="center", va="bottom",
                    fontsize=14, fontweight="bold", color="#2563EB", fontstyle="italic")
        if n2 > 0:
            ax.text(np.mean(x2), max_cov*1.15, g2, ha="center", va="bottom",
                    fontsize=14, fontweight="bold", color="#DC2626", fontstyle="italic")

        # Chromosome numbers next to breakpoint
        ax.text(bp_x-0.3, max_cov*0.95, chr1_num, ha="right", va="center",
                fontsize=10, fontweight="bold", color="#2563EB")
        ax.text(bp_x+0.3, max_cov*0.95, chr2_num, ha="left", va="center",
                fontsize=10, fontweight="bold", color="#DC2626")

        # Exon labels
        all_x = list(x1) + [bp_x] + list(x2)
        all_labels = g1_labels + [""] + g2_labels
        ax.set_xticks(all_x)
        ax.set_xticklabels(all_labels, fontsize=5, rotation=0)

        # Box-style axes
        ax.set_xlim(-0.8, n1+1+n2-0.2)
        ax.set_ylim(0, max_cov*1.35)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(1.2)

        ax.set_xlabel("Exons", fontsize=12, fontweight="bold")
        ax.set_ylabel("Coverage", fontsize=12, fontweight="bold")
        ax.tick_params(axis="y", labelsize=9)

        label_normal = "normal (immune)" if has_normal else "overall avg"
        ax.set_title(f"{g1}\u2013{g2} gene fusion coverage",
                     fontsize=14, fontweight="bold", pad=30)

        fig.tight_layout()
        fig.savefig(f"{out_dir}/{filename}.png", dpi=300, bbox_inches="tight", facecolor="white")
        fig.savefig(f"{out_dir}/{filename}.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig)

    results_volume.commit()
    print(f"\nALL {total} DIAGRAMS COMPLETE")
    return {"status": "success", "total": total}


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(step: str = "all"):
    """step: all | align | plot"""

    if step in ("all", "align"):
        print(f"\n{'='*70}")
        print("STEP 1: STAR ALIGNMENT — 6 IMMUNE SAMPLES (batches of 3)")
        print(f"{'='*70}")

        items = list(IMM_SAMPLES.items())
        for batch_start in range(0, len(items), 3):
            batch = items[batch_start:batch_start+3]
            print(f"\n  --- Batch {batch_start//3+1} ---")
            handles = []
            for patient, cohp_id in batch:
                print(f"  Spawning: {patient} imm ({cohp_id})")
                h = align_immune.spawn(cohp_id)
                handles.append((patient, cohp_id, h))

            for patient, cohp_id, h in handles:
                result = h.get()
                s = result.get("status","?")
                if s == "success":
                    print(f"  [OK] {patient} imm: {result.get('size_gb','?')} GB, {result.get('elapsed_min','?')} min")
                elif s == "skipped":
                    print(f"  [SKIP] {patient} imm: already exists")
                else:
                    print(f"  [FAIL] {patient} imm: {result}")

    if step in ("all", "plot"):
        print(f"\n{'='*70}")
        print("STEP 2: REGENERATING 38 FUSION DIAGRAMS WITH NORMAL BASELINE")
        print(f"{'='*70}")
        result = regenerate_diagrams.remote()
        print(f"  Result: {result}")

    print(f"\n{'='*70}")
    print("COMPLETE")
    print(f"{'='*70}")
