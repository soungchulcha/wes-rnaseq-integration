"""RNA-seq Pipeline (STAR + featureCounts + HLA typing).

Processes tumor RNA-seq data for a single patient:
  Step 1: STAR 2-pass alignment
  Step 2: featureCounts gene expression quantification
  Step 3: HLA typing with OptiType

Usage:
    # Run full RNA-seq pipeline for Patient 1
    modal run run_rnaseq_pipeline.py --patient Patient_1

    # Run a single step
    modal run run_rnaseq_pipeline.py --patient Patient_1 --step align
    modal run run_rnaseq_pipeline.py --patient Patient_1 --step quantify
    modal run run_rnaseq_pipeline.py --patient Patient_1 --step hla

    # Check results
    modal run run_rnaseq_pipeline.py --patient Patient_1 --step check
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

# ─── Configuration (inlined to avoid import issues on Modal) ────────────────
RNA_VOLUME_NAME = "bulk-RNA"
REF_VOLUME_NAME = "reference-genome"
RESULTS_VOLUME_NAME = "output-result"

rna_volume = modal.Volume.from_name(RNA_VOLUME_NAME, create_if_missing=True)
ref_volume = modal.Volume.from_name(REF_VOLUME_NAME, create_if_missing=True)
results_volume = modal.Volume.from_name(RESULTS_VOLUME_NAME, create_if_missing=True)

REF_DIR = "/ref"
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
STAR_GENOME_DIR = f"{REF_DIR}/star_index"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"

PATIENTS = {
    "Patient_1": {
        "normal_id": "42966_Normal_1_S1",
        "tumor_id": "42968_Tumor_1_S3",
        "rna_id": "COHP_52893",
    },
    "Patient_2": {
        "normal_id": "42967_Normal_2_S2",
        "tumor_id": "42969_Tumor_2_S4",
        "rna_id": "COHP_52895",
    },
    "Patient_3": {
        "normal_id": "42970_Normal_3_S5",
        "tumor_id": "42972_Tumor_3_S7",
        "rna_id": "COHP_52897",
    },
    "Patient_4": {
        "normal_id": "42971_Normal_4_S6",
        "tumor_id": "42973_Tumor_4_S8",
        "rna_id": "COHP_52899",
    },
    "Patient_5": {
        "normal_id": "42974_Normal_5_S9",
        "tumor_id": "42976_Tumor_5_S11",
        "rna_id": "COHP_52901",
    },
    "Patient_7": {
        "normal_id": "42975_Normal_7_S10",
        "tumor_id": "42977_Tumor_7_S12",
        "rna_id": "COHP_52903",
    },
    "Patient_8": {
        "normal_id": "42978_Normal_8_S13",
        "tumor_id": "42980_Tumor_8_S15",
        "rna_id": "COHP_52904",
    },
    "Patient_9": {
        "normal_id": "42979_Normal_9_S14",
        "tumor_id": "42981_Tumor_9_S16",
        "rna_id": "COHP_52905",
    },
}

STAR_CPU = 16
STAR_MEM = 65536
STAR_TIMEOUT = 3600 * 8

INTEGRATE_CPU = 4
INTEGRATE_MEM = 16384
INTEGRATE_TIMEOUT = 3600 * 4

app = modal.App("rnaseq-pipeline")

# ─── Docker Image with RNA-seq tools ─────────────────────────────────────────
rnaseq_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
    )
    .run_commands(
        # Install STAR
        "wget -q https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz",
        "tar xzf 2.7.11b.tar.gz",
        "cp STAR-2.7.11b/bin/Linux_x86_64_static/STAR /usr/local/bin/",
        "rm -rf STAR-2.7.11b 2.7.11b.tar.gz",
        # Install samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # Install subread (featureCounts)
        "wget -q https://github.com/ShiLab-Bioinformatics/subread/releases/download/2.0.6/subread-2.0.6-Linux-x86_64.tar.gz",
        "tar xzf subread-2.0.6-Linux-x86_64.tar.gz",
        "cp subread-2.0.6-Linux-x86_64/bin/* /usr/local/bin/ 2>/dev/null || true",
        "rm -rf subread-2.0.6*",
    )
    .pip_install("pandas", "numpy")
)

# OptiType image for HLA typing
hla_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
        "razers3",
    )
    .run_commands(
        # Install samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("optitype", "pysam", "pandas", "numpy", "matplotlib", "pyomo")
)

# Volume mount paths
RNA_DATA = "/rna"
RESULTS = "/results"


# =============================================================================
# STEP 1: STAR 2-PASS ALIGNMENT
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={RNA_DATA: rna_volume, REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=STAR_TIMEOUT,
    memory=STAR_MEM,
    cpu=STAR_CPU,
)
def align_rna(patient_name: str):
    """STAR 2-pass alignment of tumor RNA-seq.

    1. STAR 1st pass — discover novel splice junctions
    2. STAR 2nd pass — final alignment using discovered junctions
    3. Sort and index BAM

    Returns path to final sorted BAM.
    """
    import subprocess
    import time
    import glob

    patient = PATIENTS[patient_name]
    rna_id = patient["rna_id"]

    out_dir = f"{RESULTS}/{patient_name}/rnaseq"
    os.makedirs(out_dir, exist_ok=True)

    final_bam = f"{out_dir}/rna.sorted.bam"

    # Check if already done
    if os.path.exists(final_bam) and os.path.getsize(final_bam) > 1024:
        print(f"SKIP: {final_bam} already exists ({os.path.getsize(final_bam) / 1024**3:.2f} GB)")
        return {"status": "skipped", "bam": final_bam}

    # Find FASTQ files
    r1_files = glob.glob(f"{RNA_DATA}/**/{rna_id}*_R1_*.fastq.gz", recursive=True)
    r2_files = glob.glob(f"{RNA_DATA}/**/{rna_id}*_R2_*.fastq.gz", recursive=True)

    if not r1_files:
        r1_files = glob.glob(f"{RNA_DATA}/{rna_id}*_R1_*.fastq.gz")
        r2_files = glob.glob(f"{RNA_DATA}/{rna_id}*_R2_*.fastq.gz")

    if not r1_files:
        # Try without R1/R2 pattern (single-end)
        r1_files = glob.glob(f"{RNA_DATA}/**/{rna_id}*.fastq.gz", recursive=True)
        r2_files = []

    if not r1_files:
        print(f"ERROR: FASTQ not found for RNA sample {rna_id}")
        print(f"RNA_DATA contents (first 20): {os.listdir(RNA_DATA)[:20]}")
        return {"status": "error", "reason": f"FASTQ not found for {rna_id}"}

    r1 = sorted(r1_files)[0]
    r2 = sorted(r2_files)[0] if r2_files else None

    print("=" * 70)
    print(f"STAR ALIGNMENT: {patient_name}")
    print("=" * 70)
    print(f"RNA Sample: {rna_id}")
    print(f"R1: {r1} ({os.path.getsize(r1) / 1024**3:.2f} GB)")
    if r2:
        print(f"R2: {r2} ({os.path.getsize(r2) / 1024**3:.2f} GB)")
    else:
        print("Mode: Single-end")
    print(f"STAR index: {STAR_GENOME_DIR}")
    print(f"GTF: {GTF}")
    print()

    start = time.time()
    pass1_dir = f"{out_dir}/_star_pass1"
    pass2_dir = f"{out_dir}/_star_pass2"
    os.makedirs(pass1_dir, exist_ok=True)
    os.makedirs(pass2_dir, exist_ok=True)

    read_files = f"{r1} {r2}" if r2 else r1

    # ── STAR Pass 1 ──────────────────────────────────────────────────────────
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

    sj_file = f"{pass1_dir}/SJ.out.tab"
    if not os.path.exists(sj_file):
        print("WARNING: No splice junction file from pass 1, proceeding with 1-pass mode")
        sj_file = None

    # ── STAR Pass 2 ──────────────────────────────────────────────────────────
    print("Pass 2: Final alignment with discovered junctions...")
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

    # Move and rename final BAM
    star_bam = f"{pass2_dir}/Aligned.sortedByCoord.out.bam"
    if not os.path.exists(star_bam):
        print(f"ERROR: STAR output BAM not found at {star_bam}")
        return {"status": "error", "step": "star_pass2", "reason": "output BAM missing"}

    os.rename(star_bam, final_bam)

    # Index
    subprocess.run(["samtools", "index", final_bam])

    # Copy gene counts
    gene_counts = f"{pass2_dir}/ReadsPerGene.out.tab"
    if os.path.exists(gene_counts):
        import shutil
        shutil.copy2(gene_counts, f"{out_dir}/star_gene_counts.tab")
        print("STAR GeneCounts saved")

    # Copy final Log
    final_log = f"{pass2_dir}/Log.final.out"
    if os.path.exists(final_log):
        import shutil
        shutil.copy2(final_log, f"{out_dir}/star_log_final.txt")
        with open(final_log) as f:
            print(f.read())

    # Clean up pass directories
    import shutil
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
        "bam": final_bam,
        "size_gb": round(final_size, 2),
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 2: GENE EXPRESSION QUANTIFICATION (featureCounts)
# =============================================================================
@app.function(
    image=rnaseq_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=INTEGRATE_TIMEOUT,
    memory=INTEGRATE_MEM,
    cpu=INTEGRATE_CPU,
)
def run_featurecounts(patient_name: str):
    """Run featureCounts for gene-level expression quantification."""
    import subprocess
    import time

    out_dir = f"{RESULTS}/{patient_name}/rnaseq"
    bam = f"{out_dir}/rna.sorted.bam"

    if not os.path.exists(bam):
        return {"status": "error", "reason": "RNA BAM not found — run align first"}

    counts_file = f"{out_dir}/gene_counts.txt"

    if os.path.exists(counts_file) and os.path.getsize(counts_file) > 100:
        print(f"SKIP: {counts_file} already exists")
        return {"status": "skipped", "counts": counts_file}

    print("=" * 70)
    print(f"featureCounts: {patient_name}")
    print("=" * 70)

    start = time.time()

    result = subprocess.run([
        "featureCounts",
        "-a", GTF,
        "-o", counts_file,
        "-T", str(INTEGRATE_CPU),
        "-p", "--countReadPairs",  # paired-end
        "-B",   # count only concordant pairs
        "-C",   # don't count chimeric fragments
        "--primary",  # count primary alignments only
        "-Q", "10",   # min mapping quality
        bam,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        # Retry as single-end if paired-end fails
        print("Paired-end featureCounts failed, trying single-end...")
        result = subprocess.run([
            "featureCounts",
            "-a", GTF,
            "-o", counts_file,
            "-T", str(INTEGRATE_CPU),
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

    # Count genes with > 0 reads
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
    print(f"Total genes: {gene_count}")
    print(f"Expressed genes (>0 reads): {expressed_genes}")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "counts": counts_file,
        "total_genes": gene_count,
        "expressed_genes": expressed_genes,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 3: HLA TYPING (OptiType)
# =============================================================================
@app.function(
    image=hla_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=INTEGRATE_TIMEOUT,
    memory=INTEGRATE_MEM,
    cpu=INTEGRATE_CPU,
)
def run_hla_typing(patient_name: str):
    """Run OptiType HLA class I typing from RNA-seq BAM."""
    import subprocess
    import time

    out_dir = f"{RESULTS}/{patient_name}/hla"
    os.makedirs(out_dir, exist_ok=True)

    rna_bam = f"{RESULTS}/{patient_name}/rnaseq/rna.sorted.bam"
    if not os.path.exists(rna_bam):
        return {"status": "error", "reason": "RNA BAM not found — run STAR alignment first"}

    result_file = f"{out_dir}/optitype_result.tsv"
    if os.path.exists(result_file) and os.path.getsize(result_file) > 10:
        print(f"SKIP: HLA results already exist")
        with open(result_file) as f:
            print(f.read())
        return {"status": "skipped", "result": result_file}

    print("=" * 70)
    print(f"HLA TYPING (OptiType): {patient_name}")
    print("=" * 70)

    start = time.time()

    # Extract reads mapping to HLA region (chr6:28477797-33448354)
    hla_bam = f"{out_dir}/hla_reads.bam"
    hla_r1 = f"{out_dir}/hla_R1.fastq"
    hla_r2 = f"{out_dir}/hla_R2.fastq"

    # Extract chr6 HLA region reads
    subprocess.run([
        "samtools", "view", "-b", "-h",
        rna_bam, "chr6:28477797-33448354",
        "-o", hla_bam,
    ], capture_output=True, text=True)

    # Also get unmapped reads (may include HLA reads not mapping to reference)
    subprocess.run(["samtools", "index", hla_bam], capture_output=True, text=True)

    # Convert to FASTQ
    subprocess.run([
        "samtools", "fastq",
        "-1", hla_r1,
        "-2", hla_r2,
        "-0", "/dev/null",
        "-s", "/dev/null",
        hla_bam,
    ], capture_output=True, text=True)

    if not os.path.exists(hla_r1) or os.path.getsize(hla_r1) < 100:
        print("WARNING: Very few HLA reads extracted. HLA typing may be unreliable.")

    # Run OptiType
    result = subprocess.run([
        "OptiTypePipeline.py",
        "-i", hla_r1, hla_r2,
        "--rna",
        "-v",
        "-o", out_dir,
        "-p", patient_name,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"OptiType ERROR: {result.stderr[:2000]}")
        # Try with just R1
        result = subprocess.run([
            "OptiTypePipeline.py",
            "-i", hla_r1,
            "--rna",
            "-v",
            "-o", out_dir,
            "-p", patient_name,
        ], capture_output=True, text=True)

    # Find and read OptiType output
    import glob
    optitype_results = glob.glob(f"{out_dir}/**/result.tsv", recursive=True)
    if not optitype_results:
        optitype_results = glob.glob(f"{out_dir}/**/*_result.tsv", recursive=True)

    hla_alleles = []
    if optitype_results:
        import shutil
        shutil.copy2(optitype_results[0], result_file)
        with open(result_file) as f:
            content = f.read()
            print(content)
            # Parse HLA alleles
            lines = content.strip().split("\n")
            if len(lines) >= 2:
                fields = lines[1].split("\t")
                hla_alleles = [f for f in fields[1:7] if f and f.startswith("A") or f.startswith("B") or f.startswith("C")]

    # Clean up temp files
    for f in [hla_bam, hla_bam + ".bai", hla_r1, hla_r2]:
        if os.path.exists(f):
            os.remove(f)

    elapsed = (time.time() - start) / 60

    print(f"\nHLA typing complete in {elapsed:.1f} minutes")
    print(f"HLA alleles: {hla_alleles}")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "hla_alleles": hla_alleles,
        "result_file": result_file,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# CHECK RESULTS
# =============================================================================
@app.function(
    volumes={RESULTS: results_volume},
    timeout=300,
)
def check_results(patient_name: str):
    """Check RNA-seq pipeline output for a patient."""
    print("=" * 70)
    print(f"RNA-seq PIPELINE STATUS: {patient_name}")
    print("=" * 70)

    for subdir in ["rnaseq", "hla"]:
        base = f"{RESULTS}/{patient_name}/{subdir}"
        if not os.path.exists(base):
            print(f"  {subdir}/: not found")
            continue

        print(f"  {subdir}/")
        for f in sorted(os.listdir(base)):
            fp = os.path.join(base, f)
            if os.path.isfile(fp):
                size = os.path.getsize(fp)
                if size >= 1024**3:
                    print(f"    {f} ({size / 1024**3:.2f} GB)")
                elif size >= 1024**2:
                    print(f"    {f} ({size / 1024**2:.1f} MB)")
                else:
                    print(f"    {f} ({size / 1024:.1f} KB)")


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(patient: str = "Patient_1", step: str = "all"):
    """RNA-seq Analysis Pipeline.

    Args:
        patient: Patient name (e.g., Patient_1)
        step: all | align | quantify | hla | check
    """
    if patient not in PATIENTS:
        print(f"Unknown patient: {patient}")
        print(f"Available: {list(PATIENTS.keys())}")
        return

    if step == "check":
        check_results.remote(patient)
        return

    if step in ("all", "align"):
        print(f"\n{'='*70}")
        print(f"STEP 1: STAR ALIGNMENT — {patient}")
        print(f"{'='*70}")
        result = align_rna.remote(patient)
        print(f"  Result: {result}")
        if result["status"] == "error":
            print("STAR alignment failed. Stopping.")
            return

    if step in ("all", "quantify"):
        print(f"\n{'='*70}")
        print(f"STEP 2: featureCounts — {patient}")
        print(f"{'='*70}")
        result = run_featurecounts.remote(patient)
        print(f"  Result: {result}")

    if step in ("all", "hla"):
        print(f"\n{'='*70}")
        print(f"STEP 3: HLA TYPING — {patient}")
        print(f"{'='*70}")
        result = run_hla_typing.remote(patient)
        print(f"  Result: {result}")

    if step == "all":
        print(f"\n{'='*70}")
        print(f"RNA-seq PIPELINE COMPLETE: {patient}")
        print(f"{'='*70}")
        check_results.remote(patient)
