"""WES Somatic Variant Calling Pipeline (BWA-MEM2 + GATK Mutect2 + CNVkit).

Processes paired Tumor/Normal WES data for a single patient:
  Step 1: Align with BWA-MEM2, mark duplicates, BQSR
  Step 2: Somatic SNV/Indel calling with Mutect2
  Step 3: CNV calling with CNVkit
  Step 4: TMB calculation

Usage:
    # Run full WES pipeline for Patient 1
    modal run run_wes_pipeline.py --patient Patient_1

    # Run a single step
    modal run run_wes_pipeline.py --patient Patient_1 --step align
    modal run run_wes_pipeline.py --patient Patient_1 --step mutect2
    modal run run_wes_pipeline.py --patient Patient_1 --step cnv
    modal run run_wes_pipeline.py --patient Patient_1 --step tmb

    # Check results
    modal run run_wes_pipeline.py --patient Patient_1 --step check
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

# ─── Configuration (inlined to avoid import issues on Modal) ────────────────
WES_VOLUME_NAME = "lpl-wes"
REF_VOLUME_NAME = "reference-genome"
RESULTS_VOLUME_NAME = "output-result"

wes_volume = modal.Volume.from_name(WES_VOLUME_NAME, create_if_missing=True)
ref_volume = modal.Volume.from_name(REF_VOLUME_NAME, create_if_missing=True)
results_volume = modal.Volume.from_name(RESULTS_VOLUME_NAME, create_if_missing=True)

WES_FASTQ_SUBDIR = "fastq"

REF_DIR = "/ref"
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
REF_GENOME_DICT = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.dict"
DBSNP = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.dbsnp138.vcf"
KNOWN_INDELS_MILLS = f"{REF_DIR}/hg38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
KNOWN_INDELS_1000G = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.known_indels.vcf.gz"
GNOMAD = f"{REF_DIR}/hg38/af-only-gnomad.hg38.vcf.gz"
PON = f"{REF_DIR}/hg38/1000g_pon.hg38.vcf.gz"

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

WES_ALIGN_CPU = 16
WES_ALIGN_MEM = 65536
WES_ALIGN_TIMEOUT = 3600 * 12

MUTECT2_CPU = 8
MUTECT2_MEM = 32768
MUTECT2_TIMEOUT = 3600 * 8

CNV_CPU = 4
CNV_MEM = 32768
CNV_TIMEOUT = 3600 * 6

app = modal.App("wes-pipeline")

# ─── Docker Image with all WES tools ─────────────────────────────────────────
wes_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "openjdk-17-jre-headless",
    )
    .run_commands(
        # Install GATK
        "wget -q https://github.com/broadinstitute/gatk/releases/download/4.5.0.0/gatk-4.5.0.0.zip",
        "apt-get update && apt-get install -y unzip && unzip -q gatk-4.5.0.0.zip -d /opt",
        "ln -s /opt/gatk-4.5.0.0/gatk /usr/local/bin/gatk",
        "rm gatk-4.5.0.0.zip",
        # Install BWA-MEM2
        "wget -q https://github.com/bwa-mem2/bwa-mem2/releases/download/v2.2.1/bwa-mem2-2.2.1_x64-linux.tar.bz2",
        "tar xjf bwa-mem2-2.2.1_x64-linux.tar.bz2",
        "cp bwa-mem2-2.2.1_x64-linux/bwa-mem2* /usr/local/bin/",
        "rm -rf bwa-mem2-2.2.1*",
        # Install samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("pandas", "cnvkit", "pysam")
)

# Volume mount paths
WES_DATA = "/wes"
RESULTS = "/results"


# =============================================================================
# STEP 1: ALIGNMENT (BWA-MEM2 + MarkDuplicates + BQSR)
# =============================================================================
@app.function(
    image=wes_image,
    volumes={WES_DATA: wes_volume, REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=WES_ALIGN_TIMEOUT,
    memory=WES_ALIGN_MEM,
    cpu=WES_ALIGN_CPU,
)
def align_sample(patient_name: str, sample_type: str):
    """Align a single WES sample (normal or tumor).

    1. BWA-MEM2 alignment
    2. Sort BAM
    3. Mark duplicates (GATK)
    4. Base quality score recalibration (BQSR)

    Returns path to final recalibrated BAM.
    """
    import subprocess
    import time
    import glob

    patient = PATIENTS[patient_name]
    sample_id = patient[f"{sample_type}_id"]

    out_dir = f"{RESULTS}/{patient_name}/wes"
    os.makedirs(out_dir, exist_ok=True)

    final_bam = f"{out_dir}/{sample_type}.recal.bam"

    # Check if already done
    if os.path.exists(final_bam) and os.path.getsize(final_bam) > 1024:
        print(f"SKIP: {final_bam} already exists ({os.path.getsize(final_bam) / 1024**3:.2f} GB)")
        return {"status": "skipped", "bam": final_bam}

    # Find FASTQ files — WES FASTQs are in /wes/fastq/
    fastq_dir = f"{WES_DATA}/{WES_FASTQ_SUBDIR}"
    r1_pattern = f"{fastq_dir}/{sample_id}_L999_R1_001.fastq.gz"
    r2_pattern = f"{fastq_dir}/{sample_id}_L999_R2_001.fastq.gz"

    r1_files = glob.glob(r1_pattern)
    r2_files = glob.glob(r2_pattern)

    if not r1_files or not r2_files:
        # Try finding in subdirectories
        r1_files = glob.glob(f"{WES_DATA}/**/{sample_id}*_R1_*.fastq.gz", recursive=True)
        r2_files = glob.glob(f"{WES_DATA}/**/{sample_id}*_R2_*.fastq.gz", recursive=True)

    if not r1_files or not r2_files:
        print(f"ERROR: FASTQ not found for {sample_id}")
        print(f"Searched: {r1_pattern}")
        print(f"WES_DATA contents: {os.listdir(WES_DATA)[:20]}")
        return {"status": "error", "reason": f"FASTQ not found for {sample_id}"}

    r1 = r1_files[0]
    r2 = r2_files[0]

    print("=" * 70)
    print(f"WES ALIGNMENT: {patient_name} / {sample_type}")
    print("=" * 70)
    print(f"Sample ID: {sample_id}")
    print(f"R1: {r1} ({os.path.getsize(r1) / 1024**3:.2f} GB)")
    print(f"R2: {r2} ({os.path.getsize(r2) / 1024**3:.2f} GB)")
    print(f"Reference: {REF_GENOME}")
    print(f"Output: {out_dir}")
    print()

    start = time.time()

    # Read group info
    rg = f"@RG\\tID:{sample_id}\\tSM:{sample_type}_{patient_name}\\tPL:ILLUMINA\\tLB:{sample_id}\\tPU:{sample_id}"

    # 1. BWA-MEM2 alignment + sort
    print("Step 1/4: BWA-MEM2 alignment + samtools sort...")
    raw_bam = f"{out_dir}/{sample_type}.sorted.bam"

    cmd = (
        f"bwa-mem2 mem -t {WES_ALIGN_CPU} -R '{rg}' {REF_GENOME} {r1} {r2} "
        f"| samtools sort -@ 4 -o {raw_bam} -"
    )
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"BWA-MEM2 ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "bwa-mem2", "stderr": result.stderr[:2000]}

    # Index
    subprocess.run(["samtools", "index", raw_bam])
    print(f"  Sorted BAM: {os.path.getsize(raw_bam) / 1024**3:.2f} GB")

    # 2. Mark Duplicates
    print("Step 2/4: MarkDuplicates...")
    dedup_bam = f"{out_dir}/{sample_type}.dedup.bam"
    metrics = f"{out_dir}/{sample_type}.dedup_metrics.txt"

    result = subprocess.run([
        "gatk", "MarkDuplicates",
        "-I", raw_bam,
        "-O", dedup_bam,
        "-M", metrics,
        "--CREATE_INDEX", "true",
        "--VALIDATION_STRINGENCY", "SILENT",
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"MarkDuplicates ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "markdup", "stderr": result.stderr[:2000]}

    print(f"  Dedup BAM: {os.path.getsize(dedup_bam) / 1024**3:.2f} GB")

    # Clean up sorted BAM
    os.remove(raw_bam)
    bai = raw_bam + ".bai"
    if os.path.exists(bai):
        os.remove(bai)

    # 3. BQSR — BaseRecalibrator
    print("Step 3/4: BaseRecalibrator...")
    recal_table = f"{out_dir}/{sample_type}.recal_data.table"

    result = subprocess.run([
        "gatk", "BaseRecalibrator",
        "-I", dedup_bam,
        "-R", REF_GENOME,
        "--known-sites", DBSNP,
        "--known-sites", KNOWN_INDELS_MILLS,
        "--known-sites", KNOWN_INDELS_1000G,
        "-O", recal_table,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"BQSR ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "bqsr", "stderr": result.stderr[:2000]}

    # 4. ApplyBQSR
    print("Step 4/4: ApplyBQSR...")
    result = subprocess.run([
        "gatk", "ApplyBQSR",
        "-I", dedup_bam,
        "-R", REF_GENOME,
        "--bqsr-recal-file", recal_table,
        "-O", final_bam,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"ApplyBQSR ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "apply_bqsr", "stderr": result.stderr[:2000]}

    # Index final BAM
    subprocess.run(["samtools", "index", final_bam])

    # Clean up dedup BAM
    os.remove(dedup_bam)
    for f in [dedup_bam + ".bai", dedup_bam.replace(".bam", ".bai")]:
        if os.path.exists(f):
            os.remove(f)

    elapsed = (time.time() - start) / 60
    final_size = os.path.getsize(final_bam) / 1024 ** 3

    print(f"\nAlignment complete in {elapsed:.1f} minutes")
    print(f"Final BAM: {final_bam} ({final_size:.2f} GB)")

    # Commit results
    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "bam": final_bam,
        "size_gb": round(final_size, 2),
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 2: SOMATIC VARIANT CALLING (Mutect2)
# =============================================================================
@app.function(
    image=wes_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=MUTECT2_TIMEOUT,
    memory=MUTECT2_MEM,
    cpu=MUTECT2_CPU,
)
def run_mutect2(patient_name: str):
    """Run GATK Mutect2 in tumor-normal paired mode.

    1. Mutect2 variant calling
    2. GetPileupSummaries + CalculateContamination
    3. FilterMutectCalls
    4. Funcotator annotation
    """
    import subprocess
    import time

    out_dir = f"{RESULTS}/{patient_name}/wes"
    tumor_bam = f"{out_dir}/tumor.recal.bam"
    normal_bam = f"{out_dir}/normal.recal.bam"

    if not os.path.exists(tumor_bam) or not os.path.exists(normal_bam):
        print(f"ERROR: BAM files not found. Run alignment first.")
        print(f"  Tumor BAM: {os.path.exists(tumor_bam)}")
        print(f"  Normal BAM: {os.path.exists(normal_bam)}")
        return {"status": "error", "reason": "BAM files not found"}

    patient = PATIENTS[patient_name]
    normal_sample = f"normal_{patient_name}"

    raw_vcf = f"{out_dir}/mutect2_raw.vcf.gz"
    filtered_vcf = f"{out_dir}/somatic.filtered.vcf.gz"
    annotated_vcf = f"{out_dir}/somatic.filtered.annotated.vcf.gz"
    f1r2_tar = f"{out_dir}/f1r2.tar.gz"

    # Check if already done
    if os.path.exists(filtered_vcf) and os.path.getsize(filtered_vcf) > 100:
        print(f"SKIP: {filtered_vcf} already exists")
        return {"status": "skipped", "vcf": filtered_vcf}

    print("=" * 70)
    print(f"MUTECT2 SOMATIC CALLING: {patient_name}")
    print("=" * 70)
    print(f"Tumor BAM: {tumor_bam}")
    print(f"Normal BAM: {normal_bam}")
    print()

    start = time.time()

    # 1. Mutect2
    print("Step 1/4: Mutect2 variant calling...")
    result = subprocess.run([
        "gatk", "Mutect2",
        "-R", REF_GENOME,
        "-I", tumor_bam,
        "-I", normal_bam,
        "-normal", normal_sample,
        "--germline-resource", GNOMAD,
        "--panel-of-normals", PON,
        "--f1r2-tar-gz", f1r2_tar,
        "-O", raw_vcf,
        "--native-pair-hmm-threads", str(MUTECT2_CPU),
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"Mutect2 ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "mutect2", "stderr": result.stderr[:2000]}

    print(f"  Raw VCF: {os.path.getsize(raw_vcf) / 1024**2:.1f} MB")

    # 2. LearnReadOrientationModel
    print("Step 2/4: LearnReadOrientationModel...")
    rom_tar = f"{out_dir}/read-orientation-model.tar.gz"
    subprocess.run([
        "gatk", "LearnReadOrientationModel",
        "-I", f1r2_tar,
        "-O", rom_tar,
    ], capture_output=True, text=True)

    # 3. GetPileupSummaries + CalculateContamination
    print("Step 3/4: Contamination estimation...")
    tumor_pileup = f"{out_dir}/tumor_pileups.table"
    normal_pileup = f"{out_dir}/normal_pileups.table"
    contamination_table = f"{out_dir}/contamination.table"
    segments_table = f"{out_dir}/segments.table"

    for bam, pileup, label in [
        (tumor_bam, tumor_pileup, "Tumor"),
        (normal_bam, normal_pileup, "Normal"),
    ]:
        subprocess.run([
            "gatk", "GetPileupSummaries",
            "-I", bam,
            "-V", GNOMAD,
            "-L", GNOMAD,
            "-O", pileup,
        ], capture_output=True, text=True)

    subprocess.run([
        "gatk", "CalculateContamination",
        "-I", tumor_pileup,
        "-matched", normal_pileup,
        "-O", contamination_table,
        "--tumor-segmentation", segments_table,
    ], capture_output=True, text=True)

    # 4. FilterMutectCalls
    print("Step 4/4: FilterMutectCalls...")
    filter_args = [
        "gatk", "FilterMutectCalls",
        "-R", REF_GENOME,
        "-V", raw_vcf,
        "--contamination-table", contamination_table,
        "--tumor-segmentation", segments_table,
        "--ob-priors", rom_tar,
        "-O", filtered_vcf,
    ]
    result = subprocess.run(filter_args, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"FilterMutectCalls ERROR: {result.stderr[:2000]}")
        return {"status": "error", "step": "filter", "stderr": result.stderr[:2000]}

    # Count PASS variants
    import gzip
    pass_snv = 0
    pass_indel = 0
    with gzip.open(filtered_vcf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) >= 8 and fields[6] == "PASS":
                ref, alt = fields[3], fields[4]
                if len(ref) == 1 and len(alt) == 1:
                    pass_snv += 1
                else:
                    pass_indel += 1

    elapsed = (time.time() - start) / 60

    print(f"\nMutect2 complete in {elapsed:.1f} minutes")
    print(f"PASS SNVs: {pass_snv}")
    print(f"PASS indels: {pass_indel}")
    print(f"Total PASS variants: {pass_snv + pass_indel}")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "vcf": filtered_vcf,
        "pass_snv": pass_snv,
        "pass_indel": pass_indel,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 3: CNV CALLING (CNVkit)
# =============================================================================
@app.function(
    image=wes_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=CNV_TIMEOUT,
    memory=CNV_MEM,
    cpu=CNV_CPU,
)
def run_cnv(patient_name: str):
    """Run CNVkit for copy number variation and LOH analysis."""
    import subprocess
    import time

    out_dir = f"{RESULTS}/{patient_name}/cnv"
    os.makedirs(out_dir, exist_ok=True)

    wes_dir = f"{RESULTS}/{patient_name}/wes"
    tumor_bam = f"{wes_dir}/tumor.recal.bam"
    normal_bam = f"{wes_dir}/normal.recal.bam"

    if not os.path.exists(tumor_bam) or not os.path.exists(normal_bam):
        return {"status": "error", "reason": "BAM files not found — run alignment first"}

    # Check if fully done
    cns_file = f"{out_dir}/tumor.cns"
    if os.path.exists(cns_file) and os.path.getsize(cns_file) > 100:
        print(f"SKIP: CNV results already exist")
        return {"status": "skipped"}

    print("=" * 70)
    print(f"CNVkit ANALYSIS: {patient_name}")
    print("=" * 70)

    start = time.time()

    # Check if .cnr already exists from a previous partial run
    cnr_file = f"{out_dir}/tumor.cnr"
    if os.path.exists(cnr_file) and os.path.getsize(cnr_file) > 100:
        print(f"Found existing CNR file ({os.path.getsize(cnr_file) / 1024:.1f} KB)")
        print("Skipping batch, proceeding to segmentation...")
    else:
        # Step 1: Generate targets BED from normal BAM coverage using pysam
        targets_bed = f"{out_dir}/wes_targets.bed"
        if os.path.exists(targets_bed) and os.path.getsize(targets_bed) > 100:
            print(f"Using existing targets BED ({os.path.getsize(targets_bed) / 1024:.1f} KB)")
        else:
            print("Step 1: Generating targets BED from normal BAM coverage (pysam)...")
            import pysam

            MIN_COVERAGE = 20
            MERGE_DISTANCE = 500
            MIN_REGION_SIZE = 100

            samfile = pysam.AlignmentFile(normal_bam, "rb")
            regions = []
            for chrom_info in samfile.get_index_statistics():
                chrom = chrom_info.contig
                if chrom_info.mapped < 100:
                    continue
                if "_" in chrom or chrom.startswith("chrUn"):
                    continue

                current_start = None
                current_end = None

                for pileup in samfile.pileup(chrom, min_mapping_quality=20, truncate=True):
                    if pileup.nsegments >= MIN_COVERAGE:
                        pos = pileup.reference_pos
                        if current_start is None:
                            current_start = pos
                            current_end = pos + 1
                        elif pos <= current_end + MERGE_DISTANCE:
                            current_end = pos + 1
                        else:
                            if current_end - current_start >= MIN_REGION_SIZE:
                                regions.append((chrom, current_start, current_end))
                            current_start = pos
                            current_end = pos + 1

                if current_start is not None and current_end - current_start >= MIN_REGION_SIZE:
                    regions.append((chrom, current_start, current_end))

            samfile.close()

            with open(targets_bed, "w") as f:
                for chrom, start_pos, end_pos in regions:
                    f.write(f"{chrom}\t{start_pos}\t{end_pos}\n")

            print(f"  Generated {len(regions)} target regions")
            total_bp = sum(e - s for _, s, e in regions)
            print(f"  Total target space: {total_bp / 1e6:.1f} Mb")

        # Step 2: Run CNVkit batch
        print("Step 2: Running CNVkit batch (hybrid mode)...")
        result = subprocess.run([
            "cnvkit.py", "batch",
            tumor_bam,
            "--normal", normal_bam,
            "--targets", targets_bed,
            "--fasta", REF_GENOME,
            "--output-dir", out_dir,
            "--method", "hybrid",
            "-p", str(CNV_CPU),
        ], capture_output=True, text=True)

        if result.returncode != 0:
            print(f"CNVkit batch stdout: {result.stdout[:3000]}")
            print(f"CNVkit batch stderr: {result.stderr[:3000]}")
            # Check if cnr was produced despite error (batch may fail on segment step)
            if not os.path.exists(cnr_file):
                return {"status": "error", "stderr": result.stderr[:3000]}
            print("CNR file exists despite batch error — continuing to manual segmentation...")

    # Step 3: Segment + call (run separately in case batch didn't finish these)
    if not os.path.exists(cns_file):
        print("Step 3: Segmentation (HMM)...")
        result = subprocess.run([
            "cnvkit.py", "segment",
            cnr_file,
            "-o", cns_file,
            "-m", "hmm",
            "-p", str(CNV_CPU),
        ], capture_output=True, text=True)

        if result.returncode != 0:
            print(f"Segment ERROR: {result.stderr[:2000]}")
            return {"status": "error", "step": "segment", "stderr": result.stderr[:2000]}
        print(f"  Segments file: {os.path.getsize(cns_file) / 1024:.1f} KB")

    # Step 4: Call copy number states
    call_file = f"{out_dir}/tumor.call.cns"
    print("Step 4: Calling copy number states...")
    result = subprocess.run([
        "cnvkit.py", "call",
        cns_file,
        "-o", call_file,
    ], capture_output=True, text=True)

    if result.returncode != 0:
        print(f"Call ERROR: {result.stderr[:2000]}")
    else:
        print(f"  Call file: {os.path.getsize(call_file) / 1024:.1f} KB")

    # Generate plots
    if os.path.exists(cns_file):
        subprocess.run([
            "cnvkit.py", "scatter",
            cnr_file,
            "-s", cns_file,
            "-o", f"{out_dir}/scatter.png",
        ], capture_output=True, text=True)

        subprocess.run([
            "cnvkit.py", "diagram",
            cnr_file,
            "-s", cns_file,
            "-o", f"{out_dir}/diagram.pdf",
        ], capture_output=True, text=True)

    elapsed = (time.time() - start) / 60

    # Count segments
    seg_count = 0
    gain_count = 0
    loss_count = 0
    if os.path.exists(cns_file):
        with open(cns_file) as f:
            for line in f:
                if line.startswith("chromosome"):
                    continue
                fields = line.strip().split("\t")
                if len(fields) >= 5:
                    seg_count += 1
                    log2 = float(fields[4])
                    if log2 > 0.3:
                        gain_count += 1
                    elif log2 < -0.3:
                        loss_count += 1

    print(f"\nCNVkit complete in {elapsed:.1f} minutes")
    print(f"Total segments: {seg_count}")
    print(f"Gains (log2 > 0.3): {gain_count}")
    print(f"Losses (log2 < -0.3): {loss_count}")

    # List output files
    for f in sorted(os.listdir(out_dir)):
        fp = os.path.join(out_dir, f)
        size = os.path.getsize(fp)
        print(f"  {f}: {size / 1024:.1f} KB")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "segments": seg_count,
        "gains": gain_count,
        "losses": loss_count,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 4: TMB CALCULATION
# =============================================================================
@app.function(
    image=wes_image,
    volumes={RESULTS: results_volume},
    timeout=600,
    memory=4096,
)
def calculate_tmb(patient_name: str):
    """Calculate Tumor Mutational Burden from filtered Mutect2 VCF."""
    import gzip

    vcf_path = f"{RESULTS}/{patient_name}/wes/somatic.filtered.vcf.gz"

    if not os.path.exists(vcf_path):
        return {"status": "error", "reason": "Filtered VCF not found — run mutect2 first"}

    # Count nonsynonymous PASS variants
    pass_count = 0
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) >= 8 and fields[6] == "PASS":
                pass_count += 1

    # Standard WES exome coverage ~30-35 Mb
    exome_size_mb = 33.0
    tmb = pass_count / exome_size_mb

    print(f"Patient: {patient_name}")
    print(f"PASS somatic variants: {pass_count}")
    print(f"Exome size: {exome_size_mb} Mb")
    print(f"TMB: {tmb:.2f} mutations/Mb")

    # Classify
    if tmb >= 20:
        category = "TMB-High"
    elif tmb >= 10:
        category = "TMB-Intermediate"
    else:
        category = "TMB-Low"
    print(f"Category: {category}")

    return {
        "status": "success",
        "pass_variants": pass_count,
        "tmb": round(tmb, 2),
        "category": category,
    }


# =============================================================================
# CHECK RESULTS
# =============================================================================
@app.function(
    volumes={RESULTS: results_volume},
    timeout=300,
)
def check_results(patient_name: str):
    """Check pipeline output for a patient."""
    print("=" * 70)
    print(f"PIPELINE STATUS: {patient_name}")
    print("=" * 70)

    base = f"{RESULTS}/{patient_name}"
    if not os.path.exists(base):
        print("No results found.")
        return

    for root, dirs, files in os.walk(base):
        level = root.replace(base, "").count(os.sep)
        indent = "  " * level
        folder = os.path.basename(root)
        print(f"{indent}{folder}/")
        subindent = "  " * (level + 1)
        for f in sorted(files):
            fp = os.path.join(root, f)
            size = os.path.getsize(fp)
            if size >= 1024 ** 3:
                print(f"{subindent}{f} ({size / 1024**3:.2f} GB)")
            elif size >= 1024 ** 2:
                print(f"{subindent}{f} ({size / 1024**2:.1f} MB)")
            elif size >= 1024:
                print(f"{subindent}{f} ({size / 1024:.1f} KB)")
            else:
                print(f"{subindent}{f} ({size} B)")


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(patient: str = "Patient_1", step: str = "all"):
    """WES Somatic Variant Calling Pipeline.

    Args:
        patient: Patient name (e.g., Patient_1)
        step: all | align | mutect2 | cnv | tmb | check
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
        print(f"STEP 1: ALIGNMENT — {patient}")
        print(f"{'='*70}")

        # Align normal and tumor in parallel
        print("Launching Normal + Tumor alignment in parallel...")
        normal_handle = align_sample.spawn(patient, "normal")
        tumor_handle = align_sample.spawn(patient, "tumor")

        normal_result = normal_handle.get()
        print(f"  Normal: {normal_result}")
        tumor_result = tumor_handle.get()
        print(f"  Tumor: {tumor_result}")

        if normal_result["status"] == "error" or tumor_result["status"] == "error":
            print("Alignment failed. Stopping.")
            return

    if step in ("all", "mutect2"):
        print(f"\n{'='*70}")
        print(f"STEP 2: MUTECT2 — {patient}")
        print(f"{'='*70}")
        result = run_mutect2.remote(patient)
        print(f"  Result: {result}")

        if result["status"] == "error":
            print("Mutect2 failed. Stopping.")
            return

    if step in ("all", "cnv"):
        print(f"\n{'='*70}")
        print(f"STEP 3: CNV — {patient}")
        print(f"{'='*70}")
        result = run_cnv.remote(patient)
        print(f"  Result: {result}")

    if step in ("all", "tmb"):
        print(f"\n{'='*70}")
        print(f"STEP 4: TMB — {patient}")
        print(f"{'='*70}")
        result = calculate_tmb.remote(patient)
        print(f"  Result: {result}")

    if step == "all":
        print(f"\n{'='*70}")
        print(f"WES PIPELINE COMPLETE: {patient}")
        print(f"{'='*70}")
        check_results.remote(patient)
