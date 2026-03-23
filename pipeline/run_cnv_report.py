"""Comprehensive CNV Analysis Report Pipeline.

Produces QC, segmentation, BAF, chromosome-level plots, purity/ploidy
estimation, gene-level CNA summary, and a markdown report.

Usage:
    modal run run_cnv_report.py --patient Patient_1
    modal run run_cnv_report.py --patient Patient_1 --step baf
    modal run run_cnv_report.py --patient Patient_1 --step report
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

# ─── Volumes ──────────────────────────────────────────────────────────────────
REF_VOLUME_NAME = "reference-genome"
RESULTS_VOLUME_NAME = "output-result"

ref_volume = modal.Volume.from_name(REF_VOLUME_NAME)
results_volume = modal.Volume.from_name(RESULTS_VOLUME_NAME, create_if_missing=True)

REF_DIR = "/ref"
RESULTS = "/results"
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
GENCODE_GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"

# ─── hg38 chromosome sizes ───────────────────────────────────────────────────
CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
    "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
    "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
    "chr22": 50818468, "chrX": 156040895,
}
CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

app = modal.App("cnv-report")

# ─── Docker image ─────────────────────────────────────────────────────────────
cnv_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "autoconf",
    )
    .run_commands(
        # samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # bcftools
        "wget -q https://github.com/samtools/bcftools/releases/download/1.21/bcftools-1.21.tar.bz2",
        "tar xjf bcftools-1.21.tar.bz2",
        "cd bcftools-1.21 && ./configure --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf bcftools-1.21*",
    )
    .pip_install("pandas", "numpy", "matplotlib", "pysam", "scipy")
)


# =============================================================================
# STEP 1: EXTRACT BAF FROM BAMs
# =============================================================================
@app.function(
    image=cnv_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 4,
    memory=32768,
    cpu=8,
)
def extract_baf(patient_name: str):
    """Extract B-allele frequencies at germline heterozygous sites.

    Uses bcftools mpileup + call on normal BAM to identify germline het SNPs,
    then extracts allele counts at those positions in both BAMs.
    """
    import subprocess
    import time
    import pandas as pd

    start = time.time()

    wes_dir = f"{RESULTS}/{patient_name}/wes"
    cnv_dir = f"{RESULTS}/{patient_name}/cnv"
    out_dir = f"{RESULTS}/{patient_name} CNV"
    os.makedirs(out_dir, exist_ok=True)

    normal_bam = f"{wes_dir}/normal.recal.bam"
    tumor_bam = f"{wes_dir}/tumor.recal.bam"
    targets_bed = f"{cnv_dir}/wes_targets.bed"

    baf_tsv = f"{out_dir}/baf_data.tsv"

    # Check if already done
    if os.path.exists(baf_tsv) and os.path.getsize(baf_tsv) > 1000:
        print(f"SKIP: BAF data already exists ({os.path.getsize(baf_tsv) / 1024:.1f} KB)")
        return {"status": "skipped", "baf_file": baf_tsv}

    for f in [normal_bam, tumor_bam, targets_bed]:
        if not os.path.exists(f):
            return {"status": "error", "reason": f"File not found: {f}"}

    print("=" * 70)
    print(f"BAF EXTRACTION: {patient_name}")
    print("=" * 70)

    # Step 1: Call germline variants in normal BAM
    print("Step 1: Calling germline variants in normal BAM (bcftools)...")
    germline_vcf = f"{out_dir}/germline_hets.vcf.gz"
    raw_vcf = f"{out_dir}/germline_raw.vcf.gz"

    # Step 1a: mpileup + call (quote paths for spaces)
    cmd_mpileup = (
        f'bcftools mpileup -f {REF_GENOME} -T {targets_bed} '
        f'-q 20 -Q 20 -d 500 -a AD,DP '
        f'--threads 4 {normal_bam} 2>"{out_dir}/mpileup.log" '
        f'| bcftools call -mv --threads 4 -Oz -o "{raw_vcf}" 2>"{out_dir}/call.log"'
    )
    result = subprocess.run(cmd_mpileup, shell=True, capture_output=True, text=True)

    if not os.path.exists(raw_vcf) or os.path.getsize(raw_vcf) < 100:
        # Print logs for debugging
        for logf in [f"{out_dir}/mpileup.log", f"{out_dir}/call.log"]:
            if os.path.exists(logf):
                with open(logf) as lf:
                    print(f"  {logf}: {lf.read()[:1000]}")
        print(f"bcftools mpileup+call failed. stderr: {result.stderr[:1000]}")
        return {"status": "error", "step": "germline_call"}

    subprocess.run(f'bcftools index "{raw_vcf}"', shell=True, capture_output=True)

    # Count raw variants
    count_raw = subprocess.run(
        f'bcftools view -H "{raw_vcf}" | wc -l',
        shell=True, capture_output=True, text=True,
    )
    print(f"  Raw germline variants: {count_raw.stdout.strip()}")

    # Step 1b: Filter for het SNPs with adequate depth
    # Use FMT/DP to disambiguate from INFO/DP
    cmd_filter = (
        f"bcftools view -v snps "
        f'-i \'GT="0/1" && FMT/DP>=20\' '
        f'"{raw_vcf}" -Oz -o "{germline_vcf}"'
    )
    result = subprocess.run(cmd_filter, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"bcftools filter ERROR: {result.stderr[:1000]}")
        # Fallback: just filter SNPs without depth filter
        cmd_filter2 = (
            f'bcftools view -v snps '
            f'"{raw_vcf}" -Oz -o "{germline_vcf}"'
        )
        subprocess.run(cmd_filter2, shell=True, capture_output=True)

    subprocess.run(f'bcftools index "{germline_vcf}"', shell=True,
                   capture_output=True)

    # Count het sites
    count_result = subprocess.run(
        f'bcftools view -H "{germline_vcf}" | wc -l',
        shell=True, capture_output=True, text=True,
    )
    n_hets = int(count_result.stdout.strip()) if count_result.stdout.strip() else 0
    print(f"  Found {n_hets} heterozygous germline SNPs")

    if n_hets == 0:
        print("WARNING: No het sites found. BAF analysis will be limited.")
        # Write empty BAF file
        pd.DataFrame(columns=[
            "chromosome", "position", "ref", "alt",
            "normal_ref_count", "normal_alt_count", "normal_baf",
            "tumor_ref_count", "tumor_alt_count", "tumor_baf",
        ]).to_csv(baf_tsv, sep="\t", index=False)
        results_volume.commit()
        return {"status": "success", "n_hets": 0, "baf_file": baf_tsv}

    # Step 2: Extract allele counts at het sites in both BAMs
    print("Step 2: Extracting allele counts from tumor BAM at het sites...")

    # Create positions BED from germline VCF
    het_bed = f"{out_dir}/het_positions.bed"
    subprocess.run(
        f'bcftools query -f \'%CHROM\\t%POS0\\t%POS\\n\' "{germline_vcf}" > "{het_bed}"',
        shell=True, capture_output=True,
    )

    # Mpileup at het sites in both BAMs
    pileup_vcf = f"{out_dir}/het_pileup.vcf.gz"
    cmd = (
        f"bcftools mpileup -f {REF_GENOME} -T {het_bed} "
        f"-q 20 -Q 20 -d 500 -a AD,DP "
        f"--threads 4 {normal_bam} {tumor_bam} 2>/dev/null "
        f"| bcftools call -mv --threads 4 2>/dev/null "
        f"| bcftools view -v snps -Oz -o {pileup_vcf} 2>/dev/null"
    )
    subprocess.run(cmd, shell=True, capture_output=True)

    # If pileup_vcf doesn't have enough data, use the germline VCF + tumor pileup
    # Alternative: use bcftools query directly on germline VCF + tumor mpileup
    print("Step 3: Computing BAF values...")

    # Parse normal genotypes from germline VCF
    normal_data = subprocess.run(
        f'bcftools query -f \'%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AD]\\n\' "{germline_vcf}"',
        shell=True, capture_output=True, text=True,
    )

    het_positions = []
    for line in normal_data.stdout.strip().split("\n"):
        if not line:
            continue
        parts = line.split("\t")
        chrom, pos, ref, alt = parts[0], int(parts[1]), parts[2], parts[3]
        ad = parts[4].split(",")
        ref_count = int(ad[0])
        alt_count = int(ad[1]) if len(ad) > 1 else 0
        total = ref_count + alt_count
        if total >= 20:
            het_positions.append({
                "chromosome": chrom,
                "position": pos,
                "ref": ref,
                "alt": alt,
                "normal_ref_count": ref_count,
                "normal_alt_count": alt_count,
                "normal_baf": alt_count / total,
            })

    print(f"  Parsed {len(het_positions)} normal het sites")

    # Get tumor allele counts using pysam (fast point queries)
    import pysam
    tumor_aln = pysam.AlignmentFile(tumor_bam, "rb")

    baf_records = []
    for site in het_positions:
        chrom = site["chromosome"]
        pos = site["position"] - 1  # 0-based for pysam
        ref_base = site["ref"]
        alt_base = site["alt"]

        # count_coverage returns tuple of 4 arrays (A, C, G, T)
        base_order = "ACGT"
        try:
            counts = tumor_aln.count_coverage(
                chrom, pos, pos + 1,
                quality_threshold=20,
                read_callback="all",
            )
            ref_idx = base_order.index(ref_base) if ref_base in base_order else -1
            alt_idx = base_order.index(alt_base) if alt_base in base_order else -1

            if ref_idx >= 0 and alt_idx >= 0:
                tumor_ref = counts[ref_idx][0]
                tumor_alt = counts[alt_idx][0]
                tumor_total = tumor_ref + tumor_alt

                if tumor_total >= 15:
                    record = dict(site)
                    record["tumor_ref_count"] = tumor_ref
                    record["tumor_alt_count"] = tumor_alt
                    record["tumor_baf"] = tumor_alt / tumor_total
                    baf_records.append(record)
        except Exception:
            continue

    tumor_aln.close()

    baf_df = pd.DataFrame(baf_records)
    baf_df.to_csv(baf_tsv, sep="\t", index=False)

    elapsed = (time.time() - start) / 60
    print(f"\nBAF extraction complete in {elapsed:.1f} minutes")
    print(f"  Total informative het sites: {len(baf_records)}")
    print(f"  Output: {baf_tsv} ({os.path.getsize(baf_tsv) / 1024:.1f} KB)")

    results_volume.commit()
    return {
        "status": "success",
        "n_hets": len(baf_records),
        "elapsed_min": round(elapsed, 1),
        "baf_file": baf_tsv,
    }


# =============================================================================
# STEP 2: GENERATE COMPREHENSIVE REPORT
# =============================================================================
@app.function(
    image=cnv_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 2,
    memory=16384,
    cpu=4,
)
def generate_report(patient_name: str):
    """Generate comprehensive CNV report with plots and gene-level summary."""
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    from matplotlib.patches import Rectangle
    from scipy import stats
    import time
    import gzip

    start = time.time()

    out_dir = f"{RESULTS}/{patient_name} CNV"
    cnv_dir = f"{RESULTS}/{patient_name}/cnv"
    wes_dir = f"{RESULTS}/{patient_name}/wes"
    os.makedirs(out_dir, exist_ok=True)

    print("=" * 70)
    print(f"CNV REPORT GENERATION: {patient_name}")
    print("=" * 70)

    # ── Load data ─────────────────────────────────────────────────────────────
    print("Loading data...")
    cnr = pd.read_csv(f"{cnv_dir}/tumor.cnr", sep="\t")
    cns = pd.read_csv(f"{cnv_dir}/tumor.cns", sep="\t")
    call_cns = pd.read_csv(f"{cnv_dir}/tumor.call.cns", sep="\t")

    # Filter to canonical chromosomes
    for df in [cnr, cns, call_cns]:
        df.drop(df[~df["chromosome"].isin(CHROM_ORDER)].index, inplace=True)

    baf_file = f"{out_dir}/baf_data.tsv"
    has_baf = os.path.exists(baf_file)
    if has_baf:
        baf_df = pd.read_csv(baf_file, sep="\t")
        has_baf = len(baf_df) > 0
        if has_baf:
            baf_df = baf_df[baf_df["chromosome"].isin(CHROM_ORDER)].copy()
            print(f"  BAF sites: {len(baf_df)}")
    else:
        baf_df = pd.DataFrame()

    print(f"  CNR bins: {len(cnr)}")
    print(f"  Segments: {len(cns)}")
    print(f"  Called segments: {len(call_cns)}")

    # ── Genomic offsets ───────────────────────────────────────────────────────
    chrom_offsets = {}
    cumulative = 0
    chrom_starts_abs = {}
    chrom_mids_abs = {}
    for c in CHROM_ORDER:
        chrom_offsets[c] = cumulative
        chrom_starts_abs[c] = cumulative
        chrom_mids_abs[c] = cumulative + CHROM_SIZES[c] / 2
        cumulative += CHROM_SIZES[c]
    genome_length = cumulative

    # Add absolute positions
    cnr["abs_pos"] = cnr["chromosome"].map(chrom_offsets) + (cnr["start"] + cnr["end"]) / 2
    cns["abs_start"] = cns["chromosome"].map(chrom_offsets) + cns["start"]
    cns["abs_end"] = cns["chromosome"].map(chrom_offsets) + cns["end"]
    call_cns["abs_start"] = call_cns["chromosome"].map(chrom_offsets) + call_cns["start"]
    call_cns["abs_end"] = call_cns["chromosome"].map(chrom_offsets) + call_cns["end"]

    if has_baf:
        baf_df["abs_pos"] = baf_df["chromosome"].map(chrom_offsets) + baf_df["position"]

    # ── QC Metrics ────────────────────────────────────────────────────────────
    print("Computing QC metrics...")
    qc = {}
    qc["total_bins"] = len(cnr)
    qc["total_segments"] = len(call_cns)
    qc["median_log2"] = float(cnr["log2"].median())
    qc["mad_log2"] = float((cnr["log2"] - cnr["log2"].median()).abs().median() * 1.4826)
    qc["mean_depth_cnr"] = float(cnr["depth"].mean())
    qc["median_depth_cnr"] = float(cnr["depth"].median())

    # Genome fractions
    call_cns["length"] = call_cns["end"] - call_cns["start"]
    total_bp = call_cns["length"].sum()
    for cn_val in sorted(call_cns["cn"].unique()):
        bp = call_cns[call_cns["cn"] == cn_val]["length"].sum()
        qc[f"fraction_cn{cn_val}"] = round(bp / total_bp, 4)

    qc["fraction_altered"] = round(
        call_cns[call_cns["cn"] != 2]["length"].sum() / total_bp, 4
    )
    qc["n_gains"] = int((call_cns["cn"] > 2).sum())
    qc["n_losses"] = int((call_cns["cn"] < 2).sum())
    qc["n_baf_sites"] = len(baf_df) if has_baf else 0

    # Somatic variants from filtered VCF
    filtered_vcf = f"{wes_dir}/somatic.filtered.vcf.gz"
    pass_count = 0
    if os.path.exists(filtered_vcf):
        with gzip.open(filtered_vcf, "rt") as f:
            for line in f:
                if not line.startswith("#"):
                    fields = line.split("\t")
                    if len(fields) >= 7 and fields[6] == "PASS":
                        pass_count += 1
    qc["pass_somatic_variants"] = pass_count
    qc["tmb"] = round(pass_count / 33.0, 2)

    # Save QC
    qc_df = pd.DataFrame([qc])
    qc_df.to_csv(f"{out_dir}/qc_metrics.tsv", sep="\t", index=False)
    print(f"  MAD(log2): {qc['mad_log2']:.4f}")
    print(f"  Fraction altered: {qc['fraction_altered']:.1%}")

    # ── Purity/Ploidy Estimation ──────────────────────────────────────────────
    print("Estimating purity and ploidy...")

    # Method: use BAF distribution at CN=2 and CN!=2 segments
    purity_est = None
    ploidy_est = None

    if has_baf and len(baf_df) > 50:
        # Mirror BAF (fold around 0.5)
        baf_df["mirror_baf"] = baf_df["tumor_baf"].apply(
            lambda x: x if x <= 0.5 else 1 - x
        )

        # For segments with LOH (cn=1), the expected BAF shift is:
        # BAF = (1 - purity * 0.5) if purity < 1
        # So the peak BAF at LOH segments tells us about purity
        # Assign each BAF site to a CN segment
        baf_cn = []
        for _, row in baf_df.iterrows():
            chrom = row["chromosome"]
            pos = row["position"]
            seg = call_cns[
                (call_cns["chromosome"] == chrom)
                & (call_cns["start"] <= pos)
                & (call_cns["end"] > pos)
            ]
            if len(seg) > 0:
                baf_cn.append(seg.iloc[0]["cn"])
            else:
                baf_cn.append(2)
        baf_df["cn"] = baf_cn

        # BAF at CN=1 segments (LOH)
        loh_baf = baf_df[baf_df["cn"] == 1]["mirror_baf"]
        if len(loh_baf) > 20:
            median_loh_baf = loh_baf.median()
            # Expected mirror BAF for CN=1: purity / (2 - purity)
            # Solving: mirror_baf = purity / (2*(2 - purity) + purity*1)
            # For simple deletion: BAF ≈ 0.5 * (1 - p) / (1 - p/2)
            # Actually for CN=1 LOH: mirror_baf = (1-p)*0.5 / ((1-p) + p*1)
            # = 0.5*(1-p)/(1) = 0.5 - p/2
            # So p ≈ 2*(0.5 - median_loh_baf) = 1 - 2*median_loh_baf
            purity_est = max(0.05, min(1.0, 1 - 2 * median_loh_baf))

        # Ploidy from weighted CN
        weighted_cn = (call_cns["cn"] * call_cns["length"]).sum() / total_bp
        ploidy_est = round(weighted_cn, 2)
    else:
        # Rough estimate from log2 distribution
        weighted_cn = (call_cns["cn"] * call_cns["length"]).sum() / total_bp
        ploidy_est = round(weighted_cn, 2)

    qc["purity_estimate"] = round(purity_est, 3) if purity_est else "N/A"
    qc["ploidy_estimate"] = ploidy_est if ploidy_est else "N/A"
    print(f"  Purity estimate: {qc['purity_estimate']}")
    print(f"  Ploidy estimate: {qc['ploidy_estimate']}")

    # ── FIGURE 1: Genome-wide Depth Ratio + BAF ──────────────────────────────
    print("Generating genome-wide overview plot...")

    fig, axes = plt.subplots(2, 1, figsize=(18, 7), height_ratios=[1, 1],
                             sharex=True, gridspec_kw={"hspace": 0.08})
    ax_dr, ax_baf = axes

    # Chromosome backgrounds
    for ax in axes:
        for idx, c in enumerate(CHROM_ORDER):
            xs = chrom_starts_abs[c]
            xe = xs + CHROM_SIZES[c]
            if idx % 2 == 0:
                ax.axvspan(xs, xe, color="#F0F0F0", alpha=0.5, zorder=0)
            if idx > 0:
                ax.axvline(xs, color="#CCCCCC", linewidth=0.3, zorder=1)

    # ── Top panel: Depth Ratio (log2) ─────────────────────────────────────
    # Subsample CNR for plotting (too many points otherwise)
    cnr_plot = cnr.sample(n=min(50000, len(cnr)), random_state=42).sort_values("abs_pos")

    # Color points by gain/loss
    colors_dr = np.where(
        cnr_plot["log2"] > 0.2, "#D73027",
        np.where(cnr_plot["log2"] < -0.2, "#4575B4", "#999999")
    )
    ax_dr.scatter(cnr_plot["abs_pos"], cnr_plot["log2"],
                  c=colors_dr, s=0.8, alpha=0.4, rasterized=True, zorder=2)

    # Overlay segments
    for _, seg in cns.iterrows():
        color = "#B2182B" if seg["log2"] > 0.2 else (
            "#2166AC" if seg["log2"] < -0.2 else "#333333"
        )
        ax_dr.plot([seg["abs_start"], seg["abs_end"]], [seg["log2"], seg["log2"]],
                   color=color, linewidth=2.0, solid_capstyle="butt", zorder=3)

    ax_dr.axhline(0, color="black", linewidth=0.5, linestyle="--", alpha=0.5)
    ax_dr.set_ylabel("log$_2$ ratio", fontsize=11, fontweight="bold")
    ax_dr.set_ylim(-2, 2)
    ax_dr.set_yticks([-2, -1, 0, 1, 2])
    ax_dr.tick_params(labelsize=8)

    # Chromosome labels on top
    for c in CHROM_ORDER:
        label = c.replace("chr", "")
        ax_dr.text(chrom_mids_abs[c], 2.15, label, ha="center", va="bottom",
                   fontsize=6.5, fontweight="bold", clip_on=False)

    ax_dr.set_title(
        f"{patient_name} — Genome-wide Depth Ratio & B-Allele Frequency",
        fontsize=13, fontweight="bold", pad=18,
    )

    # ── Bottom panel: BAF ─────────────────────────────────────────────────
    if has_baf and len(baf_df) > 0:
        baf_plot = baf_df.sample(n=min(50000, len(baf_df)), random_state=42)
        ax_baf.scatter(
            baf_plot["abs_pos"], baf_plot["tumor_baf"],
            c="#2CA02C", s=0.8, alpha=0.4, rasterized=True, zorder=2,
        )

    ax_baf.axhline(0.5, color="black", linewidth=0.5, linestyle="--", alpha=0.5)
    ax_baf.set_ylabel("Tumor BAF", fontsize=11, fontweight="bold")
    ax_baf.set_ylim(-0.02, 1.02)
    ax_baf.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax_baf.tick_params(labelsize=8)
    ax_baf.set_xlabel("Genomic position", fontsize=10)
    ax_baf.set_xlim(0, genome_length)
    ax_baf.set_xticks([])

    for ax in axes:
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)

    plt.tight_layout()
    overview_png = f"{out_dir}/CNV_LPL_1_depth_BAF.png"
    overview_pdf = f"{out_dir}/CNV_LPL_1_depth_BAF.pdf"
    fig.savefig(overview_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(overview_pdf, bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"  Saved: {overview_png}")

    # ── FIGURE 2: Per-chromosome BAF + DepthRatio ─────────────────────────
    print("Generating per-chromosome plots...")

    n_chroms = len(CHROM_ORDER)
    fig, axes = plt.subplots(n_chroms, 2, figsize=(16, n_chroms * 1.8),
                             gridspec_kw={"wspace": 0.3, "hspace": 0.4})

    for idx, chrom in enumerate(CHROM_ORDER):
        ax_lr = axes[idx, 0]
        ax_b = axes[idx, 1]
        chrom_size = CHROM_SIZES[chrom]
        label = chrom.replace("chr", "")

        # Depth ratio
        c_cnr = cnr[cnr["chromosome"] == chrom]
        c_cns = cns[cns["chromosome"] == chrom]
        midpoints = (c_cnr["start"] + c_cnr["end"]) / 2

        colors_c = np.where(
            c_cnr["log2"].values > 0.2, "#D73027",
            np.where(c_cnr["log2"].values < -0.2, "#4575B4", "#BBBBBB")
        )
        ax_lr.scatter(midpoints, c_cnr["log2"], c=colors_c, s=1.5,
                      alpha=0.5, rasterized=True)

        for _, seg in c_cns.iterrows():
            color = "#B2182B" if seg["log2"] > 0.2 else (
                "#2166AC" if seg["log2"] < -0.2 else "#333333"
            )
            ax_lr.plot([seg["start"], seg["end"]], [seg["log2"], seg["log2"]],
                       color=color, linewidth=2.5, solid_capstyle="butt")

        ax_lr.axhline(0, color="black", linewidth=0.3, linestyle="--", alpha=0.5)
        ax_lr.set_xlim(0, chrom_size)
        ax_lr.set_ylim(-2, 2)
        ax_lr.set_ylabel(f"chr{label}", fontsize=8, fontweight="bold", rotation=0,
                         labelpad=25, va="center")
        ax_lr.tick_params(labelsize=6)
        if idx == 0:
            ax_lr.set_title("Depth Ratio (log₂)", fontsize=10, fontweight="bold")
        if idx < n_chroms - 1:
            ax_lr.set_xticklabels([])

        # BAF
        if has_baf:
            c_baf = baf_df[baf_df["chromosome"] == chrom]
            if len(c_baf) > 0:
                ax_b.scatter(c_baf["position"], c_baf["tumor_baf"],
                             c="#2CA02C", s=1.5, alpha=0.5, rasterized=True)

        ax_b.axhline(0.5, color="black", linewidth=0.3, linestyle="--", alpha=0.5)
        ax_b.set_xlim(0, chrom_size)
        ax_b.set_ylim(-0.02, 1.02)
        ax_b.tick_params(labelsize=6)
        if idx == 0:
            ax_b.set_title("Tumor BAF", fontsize=10, fontweight="bold")
        if idx < n_chroms - 1:
            ax_b.set_xticklabels([])

        for ax in [ax_lr, ax_b]:
            for spine in ["top", "right"]:
                ax.spines[spine].set_visible(False)

    fig.suptitle(f"{patient_name} — Chromosome-level CNV & BAF",
                 fontsize=14, fontweight="bold", y=1.0)
    chr_png = f"{out_dir}/CNV_LPL_1_chr_detail.png"
    chr_pdf = f"{out_dir}/CNV_LPL_1_chr_detail.pdf"
    fig.savefig(chr_png, dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(chr_pdf, bbox_inches="tight", facecolor="white")
    plt.close()
    print(f"  Saved: {chr_png}")

    # ── Gene-level CNA Summary ────────────────────────────────────────────
    print("Generating gene-level CNA summary...")

    # Parse GENCODE GTF for protein-coding genes
    genes = []
    if os.path.exists(GENCODE_GTF):
        with open(GENCODE_GTF) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.strip().split("\t")
                if len(fields) < 9 or fields[2] != "gene":
                    continue
                attrs = fields[8]
                if 'gene_type "protein_coding"' not in attrs:
                    continue
                chrom = fields[0]
                if chrom not in CHROM_ORDER:
                    continue
                start = int(fields[3])
                end = int(fields[4])
                # Extract gene name
                for attr in attrs.split(";"):
                    attr = attr.strip()
                    if attr.startswith("gene_name"):
                        gene_name = attr.split('"')[1]
                        genes.append({
                            "gene": gene_name,
                            "chromosome": chrom,
                            "start": start,
                            "end": end,
                        })
                        break
        print(f"  Parsed {len(genes)} protein-coding genes from GENCODE")

    # Map genes to CN segments
    gene_cna_records = []
    for g in genes:
        chrom = g["chromosome"]
        mid = (g["start"] + g["end"]) / 2
        seg = call_cns[
            (call_cns["chromosome"] == chrom)
            & (call_cns["start"] <= mid)
            & (call_cns["end"] > mid)
        ]
        if len(seg) > 0:
            s = seg.iloc[0]
            cn_state = "neutral"
            if s["cn"] == 0:
                cn_state = "homozygous_deletion"
            elif s["cn"] == 1:
                cn_state = "hemizygous_loss"
            elif s["cn"] == 3:
                cn_state = "gain"
            elif s["cn"] >= 4:
                cn_state = "amplification"

            gene_cna_records.append({
                "gene": g["gene"],
                "chromosome": chrom,
                "start": g["start"],
                "end": g["end"],
                "cn": int(s["cn"]),
                "log2": round(s["log2"], 4),
                "cn_state": cn_state,
            })

    gene_cna_df = pd.DataFrame(gene_cna_records)
    gene_cna_tsv = f"{out_dir}/gene_level_cna.tsv"
    gene_cna_df.to_csv(gene_cna_tsv, sep="\t", index=False)

    # Cancer gene highlights
    cancer_genes = [
        "TP53", "KRAS", "NRAS", "BRAF", "PIK3CA", "PTEN", "APC", "SMAD4",
        "EGFR", "ERBB2", "MYC", "CCND1", "CDK4", "CDK6", "RB1", "CDKN2A",
        "BRCA1", "BRCA2", "ATM", "PALB2", "MLH1", "MSH2", "MSH6", "PMS2",
        "FGFR1", "FGFR2", "FGFR3", "MET", "ALK", "ROS1", "RET",
        "NOTCH1", "NOTCH2", "JAK2", "STAT3", "BCL2", "BCL6", "MYD88",
        "ARID1A", "KMT2D", "CREBBP", "EP300", "EZH2", "NF1", "NF2",
        "VHL", "FBXW7", "SOX2", "KLF4",
    ]

    cancer_cna = gene_cna_df[
        (gene_cna_df["gene"].isin(cancer_genes))
        & (gene_cna_df["cn"] != 2)
    ].copy()
    cancer_cna_tsv = f"{out_dir}/cancer_gene_cna.tsv"
    cancer_cna.to_csv(cancer_cna_tsv, sep="\t", index=False)

    n_altered_genes = len(gene_cna_df[gene_cna_df["cn"] != 2])
    print(f"  Altered protein-coding genes: {n_altered_genes}")
    print(f"  Altered cancer genes: {len(cancer_cna)}")

    # ── Markdown Report ───────────────────────────────────────────────────
    print("Writing markdown report...")

    report_lines = [
        f"# CNV Analysis Report: {patient_name}",
        "",
        f"**Date:** {time.strftime('%Y-%m-%d %H:%M')}",
        f"**Pipeline:** CNVkit (HMM segmentation) + bcftools BAF extraction",
        "",
        "---",
        "",
        "## 1. QC Summary",
        "",
        "| Metric | Value |",
        "|--------|-------|",
        f"| Total CNR bins | {qc['total_bins']:,} |",
        f"| Total segments | {qc['total_segments']:,} |",
        f"| Median log2 ratio | {qc['median_log2']:.4f} |",
        f"| MAD (log2) | {qc['mad_log2']:.4f} |",
        f"| Mean depth (bins) | {qc['mean_depth_cnr']:.1f}x |",
        f"| Median depth (bins) | {qc['median_depth_cnr']:.1f}x |",
        f"| BAF informative sites | {qc['n_baf_sites']:,} |",
        f"| PASS somatic variants | {qc['pass_somatic_variants']:,} |",
        f"| TMB | {qc['tmb']} mut/Mb |",
        "",
        "## 2. Purity & Ploidy Estimates",
        "",
        "| Parameter | Estimate |",
        "|-----------|----------|",
        f"| Tumor purity | {qc['purity_estimate']} |",
        f"| Tumor ploidy | {qc['ploidy_estimate']} |",
        "",
        "> *Purity estimated from BAF shift at LOH segments.*",
        "> *Ploidy = weighted average CN across all segments.*",
        "",
        "## 3. Copy Number Alteration Summary",
        "",
        "| CN State | Segments | Genome Fraction |",
        "|----------|----------|-----------------|",
    ]

    for cn_val in sorted(call_cns["cn"].unique()):
        n_segs = int((call_cns["cn"] == cn_val).sum())
        frac = qc.get(f"fraction_cn{cn_val}", 0)
        cn_label = {0: "Hom. Del", 1: "Het. Loss", 2: "Neutral",
                    3: "Gain", 4: "Amp"}.get(cn_val, f"CN={cn_val}")
        report_lines.append(f"| {cn_label} (CN={cn_val}) | {n_segs} | {frac:.1%} |")

    report_lines.extend([
        "",
        f"**Fraction of genome altered:** {qc['fraction_altered']:.1%}",
        "",
        "## 4. Key Cancer Gene Alterations",
        "",
    ])

    if len(cancer_cna) > 0:
        report_lines.extend([
            "| Gene | Chromosome | CN | log2 | State |",
            "|------|------------|-----|------|-------|",
        ])
        for _, row in cancer_cna.iterrows():
            report_lines.append(
                f"| {row['gene']} | {row['chromosome']} | {row['cn']} | "
                f"{row['log2']:.3f} | {row['cn_state']} |"
            )
    else:
        report_lines.append("*No cancer gene copy number alterations detected.*")

    report_lines.extend([
        "",
        "## 5. Output Files",
        "",
        "| File | Description |",
        "|------|-------------|",
        "| `CNV_LPL_1_depth_BAF.png/pdf` | Genome-wide depth ratio + BAF overview |",
        "| `CNV_LPL_1_chr_detail.png/pdf` | Per-chromosome depth ratio + BAF |",
        "| `gene_level_cna.tsv` | All protein-coding gene CN states |",
        "| `cancer_gene_cna.tsv` | Cancer gene CN alterations only |",
        "| `baf_data.tsv` | Raw BAF data at germline het sites |",
        "| `qc_metrics.tsv` | QC metrics summary |",
        "| `CNV_LPL_1_report.md` | This report |",
        "",
        "## 6. Methods",
        "",
        "**Segmentation:** CNVkit v0.9.13, HMM segmentation, with targets recovered",
        "from normal BAM coverage (hybrid capture regions inferred from data).",
        "",
        "**BAF extraction:** Germline heterozygous SNPs identified by bcftools",
        "mpileup + call on the normal BAM at WES target regions. Tumor allele",
        "counts extracted at those positions using pysam.",
        "",
        "**Purity estimation:** Based on the median mirrored BAF at LOH (CN=1)",
        "segments: purity = 1 - 2 * median(mirror_BAF).",
        "",
        "**Gene annotation:** GENCODE v44 protein-coding genes intersected with",
        "called CN segments.",
        "",
        "---",
        f"*Generated by CNV Report Pipeline v1.0*",
    ])

    report_md = f"{out_dir}/CNV_LPL_1_report.md"
    with open(report_md, "w") as f:
        f.write("\n".join(report_lines))

    # ── Summary ───────────────────────────────────────────────────────────
    elapsed = (time.time() - start) / 60
    print(f"\nReport generation complete in {elapsed:.1f} minutes")
    print(f"Output directory: {out_dir}")

    # List all output files
    for fname in sorted(os.listdir(out_dir)):
        fpath = os.path.join(out_dir, fname)
        size = os.path.getsize(fpath)
        print(f"  {fname}: {size / 1024:.1f} KB")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "elapsed_min": round(elapsed, 1),
        "qc": qc,
        "n_altered_genes": n_altered_genes,
        "n_cancer_gene_cna": len(cancer_cna),
    }


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(patient: str = "Patient_1", step: str = "all"):
    """CNV Analysis Report Pipeline.

    Args:
        patient: Patient name (e.g., Patient_1)
        step: all | baf | report
    """
    if step in ("all", "baf"):
        print(f"\n{'='*70}")
        print(f"STEP 1: BAF EXTRACTION — {patient}")
        print(f"{'='*70}")
        result = extract_baf.remote(patient)
        print(f"  Result: {result}")

        if result["status"] == "error":
            print("BAF extraction failed.")
            if step == "baf":
                return

    if step in ("all", "report"):
        print(f"\n{'='*70}")
        print(f"STEP 2: REPORT GENERATION — {patient}")
        print(f"{'='*70}")
        result = generate_report.remote(patient)
        print(f"  Result: {result}")

    print(f"\n{'='*70}")
    print(f"CNV REPORT PIPELINE COMPLETE: {patient}")
    print(f"{'='*70}")
