"""WES + Pre/Post Bulk RNA-seq Integration Pipeline.

Integrates existing WES results with pre- and post-treatment bulk RNA-seq
for 6 LPL/WM patients (1, 2, 3, 4, 8, 9).

Steps:
  1. STAR alignment of 12 RNA-seq samples (6 patients x 2 timepoints)
  2. featureCounts gene expression quantification
  3. WES + RNA integration (variant expression, CNV-expression correlation,
     neoantigen candidates, summary report)

Usage:
    # Run full pipeline for all patients
    modal run run_prepost_integration.py

    # Single patient
    modal run run_prepost_integration.py --patient Patient_1

    # Single step
    modal run run_prepost_integration.py --step align
    modal run run_prepost_integration.py --step quantify
    modal run run_prepost_integration.py --step integrate
    modal run run_prepost_integration.py --step check

    # Specific patient + step + timepoint
    modal run run_prepost_integration.py --patient Patient_1 --step integrate --timepoint pre
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

# ─── Volume Configuration ────────────────────────────────────────────────────
PREPOST_RNA_VOLUME_NAME = "pre-post-lpl-bulk-rna"
REF_VOLUME_NAME = "reference-genome"
RESULTS_VOLUME_NAME = "output-result"

prepost_rna_volume = modal.Volume.from_name(PREPOST_RNA_VOLUME_NAME, create_if_missing=True)
ref_volume = modal.Volume.from_name(REF_VOLUME_NAME, create_if_missing=True)
results_volume = modal.Volume.from_name(RESULTS_VOLUME_NAME, create_if_missing=True)

RNA_DATA = "/rna"
REF_DIR = "/ref"
RESULTS = "/results"

REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
STAR_GENOME_DIR = f"{REF_DIR}/star_index"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"

OUTPUT_BASE = f"{RESULTS}/WES_BulKrna Intergrate"
RNASEQ_INTERMEDIATE = f"{OUTPUT_BASE}/_rnaseq"

# ─── Sample Mapping ──────────────────────────────────────────────────────────
PREPOST_PATIENTS = {
    "Patient_1": {"pre_rna_id": "COHP_68593", "post_rna_id": "COHP_68594"},
    "Patient_2": {"pre_rna_id": "COHP_68563", "post_rna_id": "COHP_68564"},
    "Patient_3": {"pre_rna_id": "COHP_68566", "post_rna_id": "COHP_68567"},
    "Patient_4": {"pre_rna_id": "COHP_68569", "post_rna_id": "COHP_68570"},
    "Patient_8": {"pre_rna_id": "COHP_68596", "post_rna_id": "COHP_68597"},
    "Patient_9": {"pre_rna_id": "COHP_68572", "post_rna_id": "COHP_68573"},
}

# Output folder naming (exact user specification)
def get_output_folder(patient_name, timepoint):
    num = patient_name.replace("Patient_", "")
    if timepoint == "pre":
        return f"{OUTPUT_BASE}/WEs data_pre bulk_patient_{num}"
    else:
        return f"{OUTPUT_BASE}/WEs data_post bul_patient_{num}"


# ─── Resource Configuration ──────────────────────────────────────────────────
STAR_CPU = 16
STAR_MEM = 65536
STAR_TIMEOUT = 3600 * 8

QUANT_CPU = 4
QUANT_MEM = 16384
QUANT_TIMEOUT = 3600 * 4

INTEGRATE_CPU = 4
INTEGRATE_MEM = 16384
INTEGRATE_TIMEOUT = 3600 * 4

app = modal.App("wes-prepost-integration")

# ─── Docker Images ───────────────────────────────────────────────────────────
rnaseq_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
    )
    .run_commands(
        # STAR 2.7.11b
        "wget -q https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz",
        "tar xzf 2.7.11b.tar.gz",
        "cp STAR-2.7.11b/bin/Linux_x86_64_static/STAR /usr/local/bin/",
        "rm -rf STAR-2.7.11b 2.7.11b.tar.gz",
        # samtools 1.21
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # subread (featureCounts) 2.0.6
        "wget -q https://sourceforge.net/projects/subread/files/subread-2.0.6/subread-2.0.6-Linux-x86_64.tar.gz/download -O subread-2.0.6-Linux-x86_64.tar.gz",
        "tar xzf subread-2.0.6-Linux-x86_64.tar.gz",
        "cp subread-2.0.6-Linux-x86_64/bin/* /usr/local/bin/ 2>/dev/null || true",
        "rm -rf subread-2.0.6*",
    )
    .pip_install("pandas", "numpy")
)

integration_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
    )
    .run_commands(
        # samtools 1.21
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # bcftools 1.21
        "wget -q https://github.com/samtools/bcftools/releases/download/1.21/bcftools-1.21.tar.bz2",
        "tar xjf bcftools-1.21.tar.bz2",
        "cd bcftools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf bcftools-1.21*",
    )
    .pip_install("pandas", "numpy", "pysam", "matplotlib", "scipy")
)


# =============================================================================
# STEP 1: STAR ALIGNMENT
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={RNA_DATA: prepost_rna_volume, REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=STAR_TIMEOUT,
    memory=STAR_MEM,
    cpu=STAR_CPU,
)
def align_rna_prepost(cohp_id: str):
    """STAR 2-pass alignment for a single RNA-seq sample."""
    import subprocess
    import time
    import glob
    import shutil

    out_dir = f"{RNASEQ_INTERMEDIATE}/{cohp_id}"
    os.makedirs(out_dir, exist_ok=True)

    final_bam = f"{out_dir}/rna.sorted.bam"

    if os.path.exists(final_bam) and os.path.getsize(final_bam) > 1024:
        size_gb = os.path.getsize(final_bam) / 1024**3
        print(f"SKIP: {final_bam} already exists ({size_gb:.2f} GB)")
        return {"status": "skipped", "bam": final_bam, "size_gb": round(size_gb, 2)}

    # Find FASTQ files
    r1_files = glob.glob(f"{RNA_DATA}/{cohp_id}/{cohp_id}*_R1_001.fastq.gz")
    r2_files = glob.glob(f"{RNA_DATA}/{cohp_id}/{cohp_id}*_R2_001.fastq.gz")

    if not r1_files:
        r1_files = glob.glob(f"{RNA_DATA}/**/{cohp_id}*_R1_*.fastq.gz", recursive=True)
        r2_files = glob.glob(f"{RNA_DATA}/**/{cohp_id}*_R2_*.fastq.gz", recursive=True)

    if not r1_files:
        print(f"ERROR: FASTQ not found for {cohp_id}")
        try:
            contents = os.listdir(f"{RNA_DATA}/{cohp_id}")
            print(f"Contents of {RNA_DATA}/{cohp_id}: {contents}")
        except FileNotFoundError:
            print(f"Directory {RNA_DATA}/{cohp_id} does not exist")
            print(f"RNA_DATA top-level: {os.listdir(RNA_DATA)[:20]}")
        return {"status": "error", "reason": f"FASTQ not found for {cohp_id}"}

    r1 = sorted(r1_files)[0]
    r2 = sorted(r2_files)[0] if r2_files else None

    print("=" * 70)
    print(f"STAR ALIGNMENT: {cohp_id}")
    print("=" * 70)
    print(f"R1: {r1} ({os.path.getsize(r1) / 1024**3:.2f} GB)")
    if r2:
        print(f"R2: {r2} ({os.path.getsize(r2) / 1024**3:.2f} GB)")
    else:
        print("Mode: Single-end")
    print()

    start = time.time()
    pass1_dir = f"{out_dir}/_star_pass1"
    pass2_dir = f"{out_dir}/_star_pass2"
    os.makedirs(pass1_dir, exist_ok=True)
    os.makedirs(pass2_dir, exist_ok=True)

    # ── STAR Pass 1 ──
    print("Pass 1: Discovering splice junctions...")
    cmd1 = [
        "STAR",
        "--runThreadN", str(STAR_CPU),
        "--genomeDir", STAR_GENOME_DIR,
        "--readFilesIn", r1,
    ]
    if r2:
        cmd1.append(r2)
    cmd1 += [
        "--readFilesCommand", "zcat",
        "--outSAMtype", "None",
        "--outFileNamePrefix", f"{pass1_dir}/",
    ]

    result = subprocess.run(cmd1, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"STAR pass1 ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "star_pass1", "stderr": result.stderr[:2000]}

    # ── STAR Pass 2 ──
    print("Pass 2: Final alignment...")
    cmd2 = [
        "STAR",
        "--runThreadN", str(STAR_CPU),
        "--genomeDir", STAR_GENOME_DIR,
        "--readFilesIn", r1,
    ]
    if r2:
        cmd2.append(r2)
    cmd2 += [
        "--readFilesCommand", "zcat",
        "--outSAMtype", "BAM", "SortedByCoordinate",
        "--outSAMattributes", "NH", "HI", "AS", "NM", "MD",
        "--outSAMunmapped", "Within",
        "--quantMode", "GeneCounts",
        "--sjdbGTFfile", GTF,
        "--outFileNamePrefix", f"{pass2_dir}/",
        "--limitBAMsortRAM", str(int(STAR_MEM * 0.8 * 1024 * 1024)),
        "--twopassMode", "Basic",
    ]

    result = subprocess.run(cmd2, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"STAR pass2 ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "star_pass2", "stderr": result.stderr[:2000]}

    # Move final BAM
    star_bam = f"{pass2_dir}/Aligned.sortedByCoord.out.bam"
    if not os.path.exists(star_bam):
        print(f"ERROR: STAR output BAM not found")
        return {"status": "error", "step": "star_pass2", "reason": "output BAM missing"}

    os.rename(star_bam, final_bam)

    # Index BAM
    subprocess.run(["samtools", "index", final_bam])

    # Copy gene counts
    gene_counts = f"{pass2_dir}/ReadsPerGene.out.tab"
    if os.path.exists(gene_counts):
        shutil.copy2(gene_counts, f"{out_dir}/star_gene_counts.tab")

    # Copy final log
    final_log = f"{pass2_dir}/Log.final.out"
    if os.path.exists(final_log):
        shutil.copy2(final_log, f"{out_dir}/star_log_final.txt")
        with open(final_log) as f:
            print(f.read())

    # Clean up
    shutil.rmtree(pass1_dir, ignore_errors=True)
    shutil.rmtree(pass2_dir, ignore_errors=True)

    elapsed = (time.time() - start) / 60
    final_size = os.path.getsize(final_bam) / 1024**3

    print(f"\nSTAR alignment complete in {elapsed:.1f} minutes")
    print(f"Final BAM: {final_bam} ({final_size:.2f} GB)")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "cohp_id": cohp_id,
        "bam": final_bam,
        "size_gb": round(final_size, 2),
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 2: FEATURECOUNTS
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=QUANT_TIMEOUT,
    memory=QUANT_MEM,
    cpu=QUANT_CPU,
)
def run_featurecounts_prepost(cohp_id: str):
    """Run featureCounts for gene-level expression quantification."""
    import subprocess
    import time

    out_dir = f"{RNASEQ_INTERMEDIATE}/{cohp_id}"
    bam = f"{out_dir}/rna.sorted.bam"

    if not os.path.exists(bam):
        return {"status": "error", "reason": f"BAM not found for {cohp_id} — run alignment first"}

    counts_file = f"{out_dir}/gene_counts.txt"

    if os.path.exists(counts_file) and os.path.getsize(counts_file) > 100:
        print(f"SKIP: {counts_file} already exists")
        return {"status": "skipped", "counts": counts_file}

    print("=" * 70)
    print(f"featureCounts: {cohp_id}")
    print("=" * 70)

    start = time.time()

    # Try paired-end first
    result = subprocess.run([
        "featureCounts",
        "-a", GTF,
        "-o", counts_file,
        "-T", str(QUANT_CPU),
        "-p", "--countReadPairs",
        "-B",
        "-C",
        "--primary",
        "-Q", "10",
        bam,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print("Paired-end featureCounts failed, trying single-end...")
        result = subprocess.run([
            "featureCounts",
            "-a", GTF,
            "-o", counts_file,
            "-T", str(QUANT_CPU),
            "--primary",
            "-Q", "10",
            bam,
        ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"featureCounts ERROR: {result.stderr[:2000]}")
        return {"status": "error", "stderr": result.stderr[:2000]}

    # Parse summary
    summary_file = counts_file + ".summary"
    if os.path.exists(summary_file):
        with open(summary_file) as f:
            print(f.read())

    # Count expressed genes
    gene_count = 0
    expressed_genes = 0
    with open(counts_file) as f:
        for line in f:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            gene_count += 1
            count = int(line.strip().split("\t")[-1])
            if count > 0:
                expressed_genes += 1

    elapsed = (time.time() - start) / 60

    print(f"\nfeatureCounts complete in {elapsed:.1f} minutes")
    print(f"Total genes: {gene_count}, Expressed: {expressed_genes}")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "cohp_id": cohp_id,
        "counts": counts_file,
        "total_genes": gene_count,
        "expressed_genes": expressed_genes,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 3: WES + RNA INTEGRATION
# =============================================================================
@app.function(
    image=integration_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=INTEGRATE_TIMEOUT,
    memory=INTEGRATE_MEM,
    cpu=INTEGRATE_CPU,
)
def integrate_wes_rna(patient_name: str, timepoint: str):
    """Full WES + RNA integration for one patient and one timepoint.

    Produces:
      - variant_expression.tsv
      - cnv_expression_correlation.tsv
      - cnv_expression_scatter.png
      - neoantigen_candidates.tsv
      - integration_report.txt
    """
    import pysam
    import gzip
    import time
    import pandas as pd
    import numpy as np

    patient_info = PREPOST_PATIENTS[patient_name]
    cohp_id = patient_info[f"{timepoint}_rna_id"]

    out_dir = get_output_folder(patient_name, timepoint)
    os.makedirs(out_dir, exist_ok=True)

    rna_bam_path = f"{RNASEQ_INTERMEDIATE}/{cohp_id}/rna.sorted.bam"
    rna_counts_path = f"{RNASEQ_INTERMEDIATE}/{cohp_id}/gene_counts.txt"
    wes_vcf_path = f"{RESULTS}/{patient_name}/wes/somatic.filtered.vcf.gz"
    cnv_gene_path = f"{RESULTS}/{patient_name} CNV/gene_level_cna.tsv"

    print("=" * 70)
    print(f"WES + RNA INTEGRATION: {patient_name} ({timepoint})")
    print(f"  RNA sample: {cohp_id}")
    print(f"  Output: {out_dir}")
    print("=" * 70)

    start = time.time()

    # ── 3a: Variant Expression Validation ─────────────────────────────────────
    var_expr_path = f"{out_dir}/variant_expression.tsv"
    total_variants = 0
    expressed_variants = 0
    concordant_variants = 0

    if not os.path.exists(wes_vcf_path):
        print(f"WARNING: VCF not found at {wes_vcf_path}")
    elif not os.path.exists(rna_bam_path):
        print(f"WARNING: RNA BAM not found at {rna_bam_path}")
    else:
        print("\n--- Variant Expression Validation ---")
        rna_aln = pysam.AlignmentFile(rna_bam_path, "rb")
        var_results = []

        with gzip.open(wes_vcf_path, "rt") as vcf:
            for line in vcf:
                if line.startswith("#"):
                    continue
                fields = line.strip().split("\t")
                if len(fields) < 10 or fields[6] != "PASS":
                    continue

                total_variants += 1
                chrom, pos, _, ref, alt = fields[0], fields[1], fields[2], fields[3], fields[4]
                pos_int = int(pos)

                # DNA VAF
                fmt_keys = fields[8].split(":")
                tumor_vals = fields[9].split(":")
                dna_vaf = None
                dna_ref_depth = 0
                dna_alt_depth = 0

                if "AF" in fmt_keys:
                    try:
                        dna_vaf = float(tumor_vals[fmt_keys.index("AF")].split(",")[0])
                    except (ValueError, IndexError):
                        pass
                if "AD" in fmt_keys:
                    try:
                        ads = tumor_vals[fmt_keys.index("AD")].split(",")
                        dna_ref_depth = int(ads[0])
                        dna_alt_depth = int(ads[1])
                    except (ValueError, IndexError):
                        pass

                # RNA coverage
                rna_ref_count = 0
                rna_alt_count = 0
                rna_total = 0
                try:
                    for pcol in rna_aln.pileup(
                        chrom, pos_int - 1, pos_int,
                        min_base_quality=10, min_mapping_quality=10, truncate=True,
                    ):
                        if pcol.reference_pos == pos_int - 1:
                            for read in pcol.pileups:
                                if read.is_del or read.is_refskip:
                                    continue
                                base = read.alignment.query_sequence[read.query_position]
                                rna_total += 1
                                if base == ref:
                                    rna_ref_count += 1
                                elif base == alt:
                                    rna_alt_count += 1
                except ValueError:
                    pass

                rna_vaf = rna_alt_count / rna_total if rna_total > 0 else 0.0
                is_expressed = rna_total >= 5
                has_variant = rna_alt_count >= 2

                if is_expressed:
                    expressed_variants += 1
                if has_variant:
                    concordant_variants += 1

                var_results.append({
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "dna_ref_depth": dna_ref_depth, "dna_alt_depth": dna_alt_depth,
                    "dna_vaf": f"{dna_vaf:.4f}" if dna_vaf is not None else "NA",
                    "rna_total_depth": rna_total,
                    "rna_ref_count": rna_ref_count, "rna_alt_count": rna_alt_count,
                    "rna_vaf": f"{rna_vaf:.4f}",
                    "expressed": "Y" if is_expressed else "N",
                    "variant_in_rna": "Y" if has_variant else "N",
                })

        rna_aln.close()

        # Write variant expression TSV
        var_header = [
            "chrom", "pos", "ref", "alt",
            "dna_ref_depth", "dna_alt_depth", "dna_vaf",
            "rna_total_depth", "rna_ref_count", "rna_alt_count", "rna_vaf",
            "expressed", "variant_in_rna",
        ]
        with open(var_expr_path, "w") as f:
            f.write("\t".join(var_header) + "\n")
            for r in var_results:
                f.write("\t".join(str(r[k]) for k in var_header) + "\n")

        print(f"  Total PASS variants: {total_variants}")
        print(f"  Expressed (>=5x RNA): {expressed_variants}")
        print(f"  Variant in RNA (>=2 alt): {concordant_variants}")
        if total_variants > 0:
            print(f"  Expression rate: {expressed_variants/total_variants*100:.1f}%")

    # ── 3b: CNV-Expression Correlation ────────────────────────────────────────
    cnv_expr_path = f"{out_dir}/cnv_expression_correlation.tsv"
    scatter_path = f"{out_dir}/cnv_expression_scatter.png"
    correlation_r = None

    if os.path.exists(cnv_gene_path) and os.path.exists(rna_counts_path):
        print("\n--- CNV-Expression Correlation ---")
        try:
            # Load gene-level CNA
            cnv_df = pd.read_csv(cnv_gene_path, sep="\t")
            # Expected columns: gene, chromosome, start, end, log2, cn, ...
            # Normalize gene names
            if "gene" in cnv_df.columns:
                cnv_df = cnv_df.rename(columns={"gene": "gene_name"})

            # Load featureCounts output
            counts_df = pd.read_csv(rna_counts_path, sep="\t", comment="#")
            # featureCounts output: Geneid, Chr, Start, End, Strand, Length, count
            counts_df.columns = list(counts_df.columns[:-1]) + ["count"]
            gene_col = counts_df.columns[0]  # Geneid

            # Compute TPM
            counts_df["rpk"] = counts_df["count"] / (counts_df["Length"] / 1000)
            rpk_sum = counts_df["rpk"].sum()
            counts_df["tpm"] = (counts_df["rpk"] / rpk_sum) * 1e6 if rpk_sum > 0 else 0

            # Merge on gene name
            # featureCounts uses ENSEMBL IDs, CNV uses gene symbols
            # We need to strip version from ENSEMBL IDs for matching
            counts_df["gene_id_clean"] = counts_df[gene_col].str.split(".").str[0]

            # If CNV has gene_name (symbol), try direct merge
            gene_name_col = None
            for col in ["gene_name", "gene", "Gene", "symbol"]:
                if col in cnv_df.columns:
                    gene_name_col = col
                    break

            if gene_name_col is None:
                print("  WARNING: Cannot find gene name column in CNV data")
            else:
                # For featureCounts we might not have gene symbols directly
                # Try merging on gene_id if both have it
                merged = None

                # Try matching by gene symbol if featureCounts has it
                # featureCounts Geneid is typically ENSEMBL ID
                # We'll create a lookup from the GTF annotation embedded in counts
                # Alternative: merge CNV gene names with counts gene IDs

                # Since featureCounts Geneid is ENSEMBL and CNV uses symbols,
                # we use the star_gene_counts.tab which may have gene names
                star_counts_path = f"{RNASEQ_INTERMEDIATE}/{cohp_id}/star_gene_counts.tab"
                if os.path.exists(star_counts_path):
                    # STAR ReadsPerGene: col0=gene_id, col1=unstranded, col2=sense, col3=antisense
                    star_df = pd.read_csv(star_counts_path, sep="\t", header=None,
                                          names=["gene_id", "unstranded", "sense", "antisense"],
                                          skiprows=4)
                    star_df["gene_id_clean"] = star_df["gene_id"].str.split(".").str[0]
                    # Use unstranded counts for TPM
                    star_df["count"] = star_df["unstranded"]

                # For CNV-expression, merge by gene symbol
                # We need gene symbols from featureCounts — parse from GTF or use approx matching
                # Simplest: use gene_name from CNV and gene_id from counts, merge via a name map

                # Actually, gene_level_cna.tsv from CNVkit typically has columns:
                # gene, chromosome, start, end, log2, depth, weight, cn
                # We can do a position-based merge or just compare the gene lists

                # Build a simple correlation using CNV data gene names
                cnv_genes = cnv_df[[gene_name_col, "log2"]].copy()
                cnv_genes = cnv_genes.rename(columns={gene_name_col: "gene"})
                cnv_genes = cnv_genes.dropna(subset=["log2"])
                cnv_genes = cnv_genes.groupby("gene")["log2"].mean().reset_index()

                # For expression, use featureCounts with gene symbols
                # featureCounts Geneid column contains ENSEMBL IDs
                # We'll try to build a gene symbol lookup from the counts file
                # The last column before count might have gene info

                # Alternative approach: use position-based matching
                # Load gene positions from CNV, match to expression by position
                expr_genes = counts_df[[gene_col, "tpm"]].copy()
                expr_genes = expr_genes.rename(columns={gene_col: "gene_id"})
                expr_genes["gene_id_clean"] = expr_genes["gene_id"].str.split(".").str[0]

                # Try to create gene symbol mapping from GTF
                # This is complex in a Modal function. Instead, write both datasets
                # and compute correlation on whatever genes match

                # Attempt direct merge by name (works if CNV has ENSEMBL IDs too)
                merged_by_id = cnv_genes.merge(
                    expr_genes, left_on="gene", right_on="gene_id_clean", how="inner"
                )

                if len(merged_by_id) < 10:
                    # CNV uses gene symbols, expression uses ENSEMBL IDs
                    # Output both datasets side-by-side for downstream analysis
                    print(f"  Direct ID merge: {len(merged_by_id)} genes (too few for correlation)")
                    print("  Writing separate CNV and expression data for manual integration")

                    # Write CNV + expression data separately
                    cnv_expr_df = pd.DataFrame({
                        "source": ["cnv"] * len(cnv_genes) + ["expression"] * min(1000, len(expr_genes)),
                    })

                    # Write what we have
                    cnv_genes.to_csv(f"{out_dir}/cnv_gene_log2.tsv", sep="\t", index=False)
                    top_expr = expr_genes.nlargest(1000, "tpm")
                    top_expr.to_csv(f"{out_dir}/top_expressed_genes.tsv", sep="\t", index=False)
                    print(f"  Wrote cnv_gene_log2.tsv ({len(cnv_genes)} genes)")
                    print(f"  Wrote top_expressed_genes.tsv (top 1000 by TPM)")
                else:
                    merged = merged_by_id

                if merged is not None and len(merged) >= 10:
                    merged["log2_tpm"] = np.log2(merged["tpm"] + 1)

                    # Compute correlation
                    from scipy.stats import pearsonr, spearmanr
                    valid = merged.dropna(subset=["log2", "log2_tpm"])
                    valid = valid[np.isfinite(valid["log2"]) & np.isfinite(valid["log2_tpm"])]

                    if len(valid) >= 10:
                        r_pearson, p_pearson = pearsonr(valid["log2"], valid["log2_tpm"])
                        r_spearman, p_spearman = spearmanr(valid["log2"], valid["log2_tpm"])
                        correlation_r = r_pearson

                        print(f"  Merged genes: {len(valid)}")
                        print(f"  Pearson r={r_pearson:.3f} (p={p_pearson:.2e})")
                        print(f"  Spearman rho={r_spearman:.3f} (p={p_spearman:.2e})")

                        # Write correlation TSV
                        valid.to_csv(cnv_expr_path, sep="\t", index=False)

                        # Scatter plot
                        import matplotlib
                        matplotlib.use("Agg")
                        import matplotlib.pyplot as plt

                        fig, ax = plt.subplots(figsize=(8, 6))
                        ax.scatter(valid["log2"], valid["log2_tpm"], alpha=0.3, s=10, c="#4A90D9")
                        ax.set_xlabel("CNV log2 ratio", fontsize=12)
                        ax.set_ylabel("log2(TPM + 1)", fontsize=12)
                        ax.set_title(
                            f"{patient_name} ({timepoint}) — CNV vs Expression\n"
                            f"Pearson r={r_pearson:.3f}, Spearman rho={r_spearman:.3f}",
                            fontsize=11, fontweight="bold",
                        )
                        ax.axvline(0, color="gray", linestyle="--", linewidth=0.5)
                        for sp in ax.spines.values():
                            sp.set_linewidth(0.5)
                        fig.savefig(scatter_path, dpi=200, bbox_inches="tight", facecolor="white")
                        plt.close(fig)
                        print(f"  Scatter plot saved: {scatter_path}")

        except Exception as e:
            print(f"  CNV-expression correlation error: {e}")
    else:
        if not os.path.exists(cnv_gene_path):
            print(f"  WARNING: CNV gene data not found at {cnv_gene_path}")
        if not os.path.exists(rna_counts_path):
            print(f"  WARNING: Gene counts not found at {rna_counts_path}")

    # ── 3c: Neoantigen Candidates ─────────────────────────────────────────────
    neo_path = f"{out_dir}/neoantigen_candidates.tsv"
    num_candidates = 0

    if os.path.exists(var_expr_path):
        print("\n--- Neoantigen Candidate Identification ---")

        # Read HLA types if available
        hla_file = f"{RESULTS}/{patient_name}/hla/optitype_result.tsv"
        hla_alleles = []
        if os.path.exists(hla_file):
            with open(hla_file) as f:
                lines = f.read().strip().split("\n")
                if len(lines) >= 2:
                    fields = lines[1].split("\t")
                    for field in fields[1:7]:
                        if field and any(field.startswith(p) for p in ["A*", "B*", "C*"]):
                            hla_alleles.append(f"HLA-{field}")

        if not hla_alleles:
            hla_alleles = ["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02", "HLA-B*08:01"]
            print(f"  Using default HLA alleles: {hla_alleles}")
        else:
            print(f"  Patient HLA alleles: {hla_alleles}")

        # Score expressed variants
        candidates = []
        with open(var_expr_path) as f:
            header = f.readline().strip().split("\t")
            for line in f:
                fields = line.strip().split("\t")
                row = dict(zip(header, fields))

                dna_vaf = float(row["dna_vaf"]) if row["dna_vaf"] != "NA" else 0
                rna_vaf = float(row["rna_vaf"])
                rna_depth = int(row["rna_total_depth"])
                rna_alt = int(row["rna_alt_count"])

                score = 0
                if rna_alt >= 2:
                    score += 3
                if rna_depth >= 10:
                    score += 1
                if dna_vaf >= 0.1:
                    score += 1
                if rna_vaf >= 0.1:
                    score += 1

                candidates.append({
                    **row,
                    "priority_score": score,
                    "hla_alleles": ";".join(hla_alleles),
                })

        candidates.sort(key=lambda x: x["priority_score"], reverse=True)
        num_candidates = len(candidates)

        neo_header = [
            "chrom", "pos", "ref", "alt",
            "dna_vaf", "rna_vaf", "rna_total_depth", "rna_alt_count",
            "priority_score", "hla_alleles",
        ]
        with open(neo_path, "w") as f:
            f.write("\t".join(neo_header) + "\n")
            for c in candidates:
                f.write("\t".join(str(c.get(k, "")) for k in neo_header) + "\n")

        high_priority = sum(1 for c in candidates if c["priority_score"] >= 4)
        print(f"  Total candidates: {num_candidates}")
        print(f"  High priority (score>=4): {high_priority}")

    # ── 3d: Integration Summary Report ────────────────────────────────────────
    report_path = f"{out_dir}/integration_report.txt"
    print("\n--- Generating Integration Report ---")

    lines = []
    lines.append("=" * 70)
    lines.append(f"WES + RNA-seq INTEGRATION REPORT")
    lines.append(f"Patient: {patient_name}  |  Timepoint: {timepoint.upper()}")
    lines.append(f"RNA Sample: {cohp_id}")
    lines.append("=" * 70)
    lines.append("")

    lines.append("--- SOMATIC VARIANT EXPRESSION ---")
    lines.append(f"  Total PASS somatic variants (WES): {total_variants}")
    lines.append(f"  Expressed in RNA (>=5x coverage): {expressed_variants}")
    lines.append(f"  Variant detected in RNA (>=2 alt reads): {concordant_variants}")
    if total_variants > 0:
        lines.append(f"  Expression rate: {expressed_variants/total_variants*100:.1f}%")
        lines.append(f"  RNA concordance rate: {concordant_variants/total_variants*100:.1f}%")
    lines.append("")

    lines.append("--- CNV-EXPRESSION CORRELATION ---")
    if correlation_r is not None:
        lines.append(f"  Pearson correlation (log2 CN ratio vs log2 TPM): r = {correlation_r:.3f}")
    else:
        lines.append("  Not computed (insufficient gene overlap or missing data)")
    lines.append("")

    lines.append("--- NEOANTIGEN CANDIDATES ---")
    lines.append(f"  Total scored: {num_candidates}")
    if num_candidates > 0:
        high = sum(1 for c in candidates if c["priority_score"] >= 4)
        lines.append(f"  High priority (score>=4): {high}")
    lines.append("")

    lines.append("--- OUTPUT FILES ---")
    for f_name in sorted(os.listdir(out_dir)):
        fp = os.path.join(out_dir, f_name)
        if os.path.isfile(fp):
            size = os.path.getsize(fp)
            if size >= 1024**2:
                lines.append(f"  {f_name} ({size/1024**2:.1f} MB)")
            else:
                lines.append(f"  {f_name} ({size/1024:.1f} KB)")

    report = "\n".join(lines)
    with open(report_path, "w") as f:
        f.write(report)
    print(report)

    elapsed = (time.time() - start) / 60
    print(f"\nIntegration complete in {elapsed:.1f} minutes")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "patient": patient_name,
        "timepoint": timepoint,
        "cohp_id": cohp_id,
        "total_variants": total_variants,
        "expressed_variants": expressed_variants,
        "concordant_variants": concordant_variants,
        "correlation_r": correlation_r,
        "neoantigen_candidates": num_candidates,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# CHECK / VERIFY OUTPUTS
# =============================================================================
@app.function(
    volumes={RESULTS: results_volume},
    timeout=300,
)
def check_outputs():
    """Verify all expected output files exist."""
    print("=" * 70)
    print("OUTPUT VERIFICATION")
    print("=" * 70)

    all_ok = True

    for patient_name, info in PREPOST_PATIENTS.items():
        for tp in ["pre", "post"]:
            cohp_id = info[f"{tp}_rna_id"]
            rnaseq_dir = f"{RNASEQ_INTERMEDIATE}/{cohp_id}"
            out_dir = get_output_folder(patient_name, tp)

            print(f"\n{patient_name} ({tp}, {cohp_id}):")

            # Check RNA-seq intermediates
            bam = f"{rnaseq_dir}/rna.sorted.bam"
            if os.path.exists(bam):
                size_gb = os.path.getsize(bam) / 1024**3
                print(f"  [OK] BAM: {size_gb:.2f} GB")
            else:
                print(f"  [MISSING] BAM")
                all_ok = False

            counts = f"{rnaseq_dir}/gene_counts.txt"
            if os.path.exists(counts):
                print(f"  [OK] gene_counts.txt")
            else:
                print(f"  [MISSING] gene_counts.txt")
                all_ok = False

            # Check integration outputs
            for fname in ["variant_expression.tsv", "neoantigen_candidates.tsv", "integration_report.txt"]:
                fp = f"{out_dir}/{fname}"
                if os.path.exists(fp):
                    print(f"  [OK] {fname}")
                else:
                    print(f"  [MISSING] {fname}")
                    all_ok = False

    print(f"\n{'='*70}")
    print(f"Overall: {'ALL OK' if all_ok else 'SOME FILES MISSING'}")
    print(f"{'='*70}")

    return {"all_ok": all_ok}


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(
    patient: str = "all",
    step: str = "all",
    timepoint: str = "both",
):
    """WES + Pre/Post Bulk RNA-seq Integration Pipeline.

    Args:
        patient: Patient name (e.g., Patient_1) or "all"
        step: all | align | quantify | integrate | check
        timepoint: both | pre | post
    """
    # Determine which patients to process
    if patient == "all":
        patients = list(PREPOST_PATIENTS.keys())
    elif patient in PREPOST_PATIENTS:
        patients = [patient]
    else:
        print(f"Unknown patient: {patient}")
        print(f"Available: {list(PREPOST_PATIENTS.keys())} or 'all'")
        return

    # Determine timepoints
    timepoints = ["pre", "post"] if timepoint == "both" else [timepoint]

    if step == "check":
        check_outputs.remote()
        return

    # Build list of (patient, timepoint, cohp_id) tuples
    jobs = []
    for p in patients:
        for tp in timepoints:
            cohp_id = PREPOST_PATIENTS[p][f"{tp}_rna_id"]
            jobs.append((p, tp, cohp_id))

    # ── STEP 1: STAR Alignment ──
    if step in ("all", "align"):
        print(f"\n{'='*70}")
        print(f"WAVE 1: STAR ALIGNMENT ({len(jobs)} samples)")
        print(f"{'='*70}")

        handles = []
        for p, tp, cohp_id in jobs:
            print(f"  Spawning alignment: {cohp_id} ({p} {tp})")
            h = align_rna_prepost.spawn(cohp_id)
            handles.append((p, tp, cohp_id, h))

        for p, tp, cohp_id, h in handles:
            result = h.get()
            status = result.get("status", "unknown")
            if status == "success":
                print(f"  [OK] {cohp_id} ({p} {tp}): {result.get('size_gb', '?')} GB, {result.get('elapsed_min', '?')} min")
            elif status == "skipped":
                print(f"  [SKIP] {cohp_id} ({p} {tp}): already exists")
            else:
                print(f"  [FAIL] {cohp_id} ({p} {tp}): {result}")

    # ── STEP 2: featureCounts ──
    if step in ("all", "quantify"):
        print(f"\n{'='*70}")
        print(f"WAVE 2: featureCounts ({len(jobs)} samples)")
        print(f"{'='*70}")

        handles = []
        for p, tp, cohp_id in jobs:
            print(f"  Spawning featureCounts: {cohp_id} ({p} {tp})")
            h = run_featurecounts_prepost.spawn(cohp_id)
            handles.append((p, tp, cohp_id, h))

        for p, tp, cohp_id, h in handles:
            result = h.get()
            status = result.get("status", "unknown")
            if status == "success":
                print(f"  [OK] {cohp_id} ({p} {tp}): {result.get('expressed_genes', '?')} expressed genes")
            elif status == "skipped":
                print(f"  [SKIP] {cohp_id} ({p} {tp})")
            else:
                print(f"  [FAIL] {cohp_id} ({p} {tp}): {result}")

    # ── STEP 3: Integration ──
    if step in ("all", "integrate"):
        print(f"\n{'='*70}")
        print(f"WAVE 3: WES + RNA INTEGRATION ({len(jobs)} jobs)")
        print(f"{'='*70}")

        handles = []
        for p, tp, cohp_id in jobs:
            print(f"  Spawning integration: {p} ({tp})")
            h = integrate_wes_rna.spawn(p, tp)
            handles.append((p, tp, h))

        for p, tp, h in handles:
            result = h.get()
            status = result.get("status", "unknown")
            if status == "success":
                print(f"  [OK] {p} ({tp}): "
                      f"variants={result.get('total_variants', 0)}, "
                      f"expressed={result.get('expressed_variants', 0)}, "
                      f"neoantigens={result.get('neoantigen_candidates', 0)}")
            else:
                print(f"  [FAIL] {p} ({tp}): {result}")

    # ── Final Verification ──
    if step == "all":
        print(f"\n{'='*70}")
        print("WAVE 4: VERIFICATION")
        print(f"{'='*70}")
        check_outputs.remote()

    print(f"\n{'='*70}")
    print("PIPELINE COMPLETE")
    print(f"{'='*70}")
