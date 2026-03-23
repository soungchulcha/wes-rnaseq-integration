"""Gene Fusion Calling Pipeline (Arriba) + Pre vs Post Comparison.

Calls gene fusions from RNA-seq BAMs using Arriba, then generates
a Figure 3i-style heatmap comparing pre vs post treatment fusions.

Usage:
    modal run run_fusion_calling.py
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
REF_GENOME = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"

RNASEQ_BASE = f"{RESULTS}/WES_BulKrna Intergrate/_rnaseq"
FUSION_OUTPUT = f"{RESULTS}/fusion_results"

SAMPLES = {
    "Patient_1": {"pre": "COHP_68593", "post": "COHP_68594"},
    "Patient_2": {"pre": "COHP_68563", "post": "COHP_68564"},
    "Patient_3": {"pre": "COHP_68566", "post": "COHP_68567"},
    "Patient_4": {"pre": "COHP_68569", "post": "COHP_68570"},
    "Patient_8": {"pre": "COHP_68596", "post": "COHP_68597"},
    "Patient_9": {"pre": "COHP_68572", "post": "COHP_68573"},
}

app = modal.App("fusion-calling")

fusion_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "libncurses-dev",
        "libdeflate-dev",
    )
    .run_commands(
        # Install samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # Install STAR (needed by Arriba)
        "wget -q https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz",
        "tar xzf 2.7.11b.tar.gz",
        "cp STAR-2.7.11b/bin/Linux_x86_64_static/STAR /usr/local/bin/",
        "rm -rf STAR-2.7.11b 2.7.11b.tar.gz",
        # Install Arriba
        "wget -q https://github.com/suhrig/arriba/releases/download/v2.4.0/arriba_v2.4.0.tar.gz",
        "tar xzf arriba_v2.4.0.tar.gz",
        "cd arriba_v2.4.0 && make -j$(nproc) && cp arriba /usr/local/bin/ && cp draw_fusions.R /usr/local/bin/ || true",
        "cp -r arriba_v2.4.0/database /opt/arriba_db",
        "rm -rf arriba_v2.4.0*",
    )
    .pip_install("pandas", "numpy", "matplotlib", "seaborn", "pysam")
)


# =============================================================================
# STEP 1: ARRIBA FUSION CALLING
# =============================================================================
@app.function(
    image=fusion_image,
    volumes={REF_DIR: ref_volume, RESULTS: results_volume},
    timeout=3600 * 8,
    memory=65536,
    cpu=16,
)
def call_fusions(patient_name: str, timepoint: str, cohp_id: str):
    """Run Arriba fusion calling on an RNA-seq BAM."""
    import subprocess
    import time

    bam_path = f"{RNASEQ_BASE}/{cohp_id}/rna.sorted.bam"
    out_dir = f"{FUSION_OUTPUT}"
    os.makedirs(out_dir, exist_ok=True)

    sample_label = f"{patient_name}_{timepoint}"
    fusions_tsv = f"{out_dir}/{sample_label}_fusions.tsv"
    discarded_tsv = f"{out_dir}/{sample_label}_fusions_discarded.tsv"

    if os.path.exists(fusions_tsv) and os.path.getsize(fusions_tsv) > 0:
        print(f"SKIP: {fusions_tsv} already exists")
        return {"status": "skipped", "sample": sample_label}

    if not os.path.exists(bam_path):
        print(f"ERROR: BAM not found: {bam_path}")
        return {"status": "error", "reason": f"BAM not found for {cohp_id}"}

    print(f"{'='*70}")
    print(f"ARRIBA FUSION CALLING: {sample_label} ({cohp_id})")
    print(f"{'='*70}")

    start = time.time()

    # Arriba needs a chimeric BAM or can work from existing sorted BAM
    # Run Arriba directly on the sorted BAM
    # Arriba blacklist/known fusions database
    blacklist = "/opt/arriba_db/blacklist_hg38_GRCh38_v2.4.0.tsv.gz"
    known_fusions = "/opt/arriba_db/known_fusions_hg38_GRCh38_v2.4.0.tsv.gz"
    protein_domains = "/opt/arriba_db/protein_domains_hg38_GRCh38_v2.4.0.gff3"

    # Check which database files exist
    for f in [blacklist, known_fusions, protein_domains]:
        if os.path.exists(f):
            print(f"  DB: {f} [OK]")
        else:
            print(f"  DB: {f} [NOT FOUND]")

    # Arriba can run on existing STAR BAM if chimeric reads are available
    # First, check if we need to re-align with chimeric output
    # Since our STAR alignment didn't include --chimOutType, we need to
    # re-run STAR with chimeric junction output for Arriba

    # Re-run STAR with chimeric output for Arriba
    star_dir = f"/tmp/{cohp_id}_star_arriba"
    os.makedirs(star_dir, exist_ok=True)

    # Extract FASTQs from BAM for re-alignment
    print("Extracting reads from BAM for chimeric alignment...")
    r1 = f"/tmp/{cohp_id}_R1.fastq.gz"
    r2 = f"/tmp/{cohp_id}_R2.fastq.gz"

    # Use samtools to convert BAM to FASTQ
    sort_cmd = subprocess.run([
        "samtools", "sort", "-n", "-@", "4", "-o", f"/tmp/{cohp_id}_namesorted.bam", bam_path
    ], capture_output=True, text=True)

    if sort_cmd.returncode != 0:
        print(f"samtools sort error: {sort_cmd.stderr[:500]}")
        return {"status": "error", "step": "namesort"}

    fastq_cmd = subprocess.run([
        "samtools", "fastq",
        "-1", r1, "-2", r2,
        "-0", "/dev/null", "-s", "/dev/null",
        "-@", "4",
        f"/tmp/{cohp_id}_namesorted.bam"
    ], capture_output=True, text=True)

    os.remove(f"/tmp/{cohp_id}_namesorted.bam")

    if not os.path.exists(r1):
        print("ERROR: FASTQ extraction failed")
        return {"status": "error", "step": "fastq_extract"}

    print(f"  R1: {os.path.getsize(r1)/1024**3:.2f} GB")
    print(f"  R2: {os.path.getsize(r2)/1024**3:.2f} GB")

    # Run STAR with chimeric output for Arriba
    print("Running STAR with chimeric output...")
    star_cmd = [
        "STAR",
        "--runThreadN", "16",
        "--genomeDir", f"{REF_DIR}/star_index",
        "--readFilesIn", r1, r2,
        "--readFilesCommand", "zcat",
        "--outSAMtype", "BAM", "Unsorted",
        "--outSAMunmapped", "Within",
        "--outBAMcompression", "0",
        "--outFilterMultimapNmax", "50",
        "--peOverlapNbasesMin", "10",
        "--alignSplicedMateMapLminOverLmate", "0.5",
        "--alignSJstitchMismatchNmax", "5", "-1", "5", "5",
        "--chimSegmentMin", "10",
        "--chimOutType", "WithinBAM", "HardClip",
        "--chimJunctionOverhangMin", "10",
        "--chimScoreDropMax", "30",
        "--chimScoreJunctionNonGTAG", "0",
        "--chimScoreSeparation", "1",
        "--chimSegmentReadGapMax", "3",
        "--chimMultimapNmax", "50",
        "--sjdbGTFfile", GTF,
        "--outFileNamePrefix", f"{star_dir}/",
    ]

    result = subprocess.run(star_cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"STAR error: {result.stderr[:1000]}")
        return {"status": "error", "step": "star_chimeric"}

    star_bam = f"{star_dir}/Aligned.out.bam"
    if not os.path.exists(star_bam):
        print("ERROR: STAR chimeric BAM not found")
        return {"status": "error", "step": "star_output"}

    # Clean up FASTQs
    os.remove(r1)
    os.remove(r2)

    # Run Arriba
    print("Running Arriba fusion detection...")
    arriba_cmd = [
        "arriba",
        "-x", star_bam,
        "-g", GTF,
        "-a", REF_GENOME,
        "-o", fusions_tsv,
        "-O", discarded_tsv,
    ]

    # Add database files if they exist
    if os.path.exists(blacklist):
        arriba_cmd += ["-b", blacklist]
    if os.path.exists(known_fusions):
        arriba_cmd += ["-k", known_fusions]
    if os.path.exists(protein_domains):
        arriba_cmd += ["-p", protein_domains]

    result = subprocess.run(arriba_cmd, capture_output=True, text=True)
    print(f"Arriba stdout: {result.stdout[:500]}")
    if result.stderr:
        print(f"Arriba stderr: {result.stderr[:500]}")

    # Clean up STAR temp files
    import shutil
    shutil.rmtree(star_dir, ignore_errors=True)

    # Parse results
    n_fusions = 0
    if os.path.exists(fusions_tsv) and os.path.getsize(fusions_tsv) > 0:
        with open(fusions_tsv) as f:
            header = f.readline()
            for line in f:
                n_fusions += 1

    elapsed = (time.time() - start) / 60

    print(f"\nFusion calling complete in {elapsed:.1f} minutes")
    print(f"Fusions found: {n_fusions}")

    # Print fusion details
    if n_fusions > 0:
        import pandas as pd
        df = pd.read_csv(fusions_tsv, sep="\t")
        for _, row in df.iterrows():
            print(f"  {row.get('#gene1', row.iloc[0])}--{row.get('gene2', row.iloc[1])}: "
                  f"confidence={row.get('confidence', 'N/A')}, "
                  f"split_reads={row.get('split_reads1', 0)+row.get('split_reads2', 0)}, "
                  f"discordant_mates={row.get('discordant_mates', 0)}")

    results_volume.commit()
    print("[OK] Results committed")

    return {
        "status": "success",
        "sample": sample_label,
        "n_fusions": n_fusions,
        "elapsed_min": round(elapsed, 1),
    }


# =============================================================================
# STEP 2: GENERATE FIGURE 3i HEATMAP
# =============================================================================
@app.function(
    image=fusion_image,
    volumes={RESULTS: results_volume},
    timeout=3600,
    memory=8192,
    cpu=4,
)
def generate_figure_3i():
    """Generate Pre vs Post fusion comparison heatmap."""
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    print("=" * 70)
    print("GENERATING FIGURE 3i: Pre vs Post Fusion Heatmap")
    print("=" * 70)

    patients = ["Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_8", "Patient_9"]
    columns = []
    for p in patients:
        num = p.replace("Patient_", "P")
        columns.append(f"{num}-Pre")
        columns.append(f"{num}-Post")

    # Load all fusion results
    all_fusions = {}  # {(gene1, gene2): {col_label: ffpm}}
    sample_total_reads = {}

    for p in patients:
        for tp in ["pre", "post"]:
            sample_label = f"{p}_{tp}"
            fusions_tsv = f"{FUSION_OUTPUT}/{sample_label}_fusions.tsv"
            num = p.replace("Patient_", "P")
            col = f"{num}-Pre" if tp == "pre" else f"{num}-Post"

            if not os.path.exists(fusions_tsv):
                print(f"  {sample_label}: fusions file NOT FOUND")
                continue

            if os.path.getsize(fusions_tsv) == 0:
                print(f"  {sample_label}: empty file (0 fusions)")
                continue

            try:
                df = pd.read_csv(fusions_tsv, sep="\t")
                if len(df) == 0:
                    print(f"  {sample_label}: 0 fusions")
                    continue

                # Get gene1 and gene2 column names (Arriba format)
                g1_col = "#gene1" if "#gene1" in df.columns else df.columns[0]
                g2_col = "gene2" if "gene2" in df.columns else df.columns[1]

                for _, row in df.iterrows():
                    gene1 = str(row[g1_col]).split("(")[0].strip()
                    gene2 = str(row[g2_col]).split("(")[0].strip()
                    fusion_name = f"{gene1}--{gene2}"

                    # Get supporting reads
                    split1 = int(row.get("split_reads1", 0))
                    split2 = int(row.get("split_reads2", 0))
                    disc = int(row.get("discordant_mates", 0))
                    total_support = split1 + split2 + disc

                    confidence = str(row.get("confidence", "low"))

                    if fusion_name not in all_fusions:
                        all_fusions[fusion_name] = {}

                    all_fusions[fusion_name][col] = {
                        "support": total_support,
                        "confidence": confidence,
                    }

                print(f"  {sample_label}: {len(df)} fusions")

            except Exception as e:
                print(f"  {sample_label}: ERROR reading file: {e}")

    if not all_fusions:
        print("No fusions found in any sample!")
        results_volume.commit()
        return {"status": "no_fusions"}

    # Filter to HIGH and MEDIUM confidence only
    filtered_fusions = {}
    for fname, samples in all_fusions.items():
        filtered_samples = {}
        for col, info in samples.items():
            if info["confidence"].lower() in ("high", "medium"):
                filtered_samples[col] = info
        if filtered_samples:
            filtered_fusions[fname] = filtered_samples

    print(f"\nTotal unique fusions (all): {len(all_fusions)}")
    print(f"High+Medium confidence fusions: {len(filtered_fusions)}")

    # Use filtered fusions for display
    all_fusions = filtered_fusions

    # Build fusion list sorted by frequency
    fusion_freq = {}
    for fname, samples in all_fusions.items():
        fusion_freq[fname] = len(samples)
    sorted_fusions = sorted(fusion_freq.keys(), key=lambda x: fusion_freq[x], reverse=True)

    # Limit to top 50 fusions
    if len(sorted_fusions) > 50:
        sorted_fusions = sorted_fusions[:50]

    print(f"Displaying top {len(sorted_fusions)} fusions (high+medium confidence)")

    # ── Build summary table ──
    summary_rows = []
    for fname in sorted_fusions:
        row = {"Fusion": fname}
        for col in columns:
            if col in all_fusions.get(fname, {}):
                info = all_fusions[fname][col]
                row[col] = info["support"]
                row[f"{col}_conf"] = info["confidence"]
            else:
                row[col] = 0
                row[f"{col}_conf"] = ""
        # Pre vs Post classification
        for p in patients:
            num = p.replace("Patient_", "P")
            pre_col = f"{num}-Pre"
            post_col = f"{num}-Post"
            pre_val = row.get(pre_col, 0)
            post_val = row.get(post_col, 0)
        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(f"{FUSION_OUTPUT}/all_fusions_summary.tsv", sep="\t", index=False)

    # ── Pre vs Post comparison ──
    comparison_rows = []
    for fname in sorted_fusions:
        for p in patients:
            num = p.replace("Patient_", "P")
            pre_col = f"{num}-Pre"
            post_col = f"{num}-Post"
            in_pre = pre_col in all_fusions.get(fname, {})
            in_post = post_col in all_fusions.get(fname, {})
            if in_pre or in_post:
                status = "Both" if (in_pre and in_post) else ("Pre-only" if in_pre else "Post-only")
                comparison_rows.append({
                    "Fusion": fname,
                    "Patient": p,
                    "Status": status,
                    "Pre_support": all_fusions.get(fname, {}).get(pre_col, {}).get("support", 0) if in_pre else 0,
                    "Post_support": all_fusions.get(fname, {}).get(post_col, {}).get("support", 0) if in_post else 0,
                })

    comp_df = pd.DataFrame(comparison_rows)
    comp_df.to_csv(f"{FUSION_OUTPUT}/pre_vs_post_comparison.tsv", sep="\t", index=False)

    print("\nPre vs Post Summary:")
    if len(comp_df) > 0:
        print(comp_df["Status"].value_counts().to_string())

    # ══════════════════════════════════════════════════════════════════════════
    # FIGURE 3i: HEATMAP
    # ══════════════════════════════════════════════════════════════════════════
    n_fusions = len(sorted_fusions)
    n_cols = len(columns)

    fig_w = max(10, n_cols * 0.84 + 4)
    fig_h = max(8, n_fusions * 0.5 + 4)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    # Color mapping
    colors_map = {
        "high": "#D32F2F",      # red - high confidence
        "medium": "#F57C00",    # orange - medium confidence
        "low": "#FDD835",       # yellow - low confidence
        "detected": "#42A5F5",  # blue - detected
        "none": "#F5F5F5",      # light gray - not detected
    }

    # Draw heatmap
    for i, fname in enumerate(sorted_fusions):
        y = n_fusions - i - 1
        for j, col in enumerate(columns):
            info = all_fusions.get(fname, {}).get(col, None)
            if info is not None:
                conf = info["confidence"].lower()
                if conf == "high":
                    color = colors_map["high"]
                elif conf == "medium":
                    color = colors_map["medium"]
                elif conf == "low":
                    color = colors_map["low"]
                else:
                    color = colors_map["detected"]

                ax.add_patch(plt.Rectangle(
                    (j - 0.4, y - 0.4), 0.8, 0.8,
                    facecolor=color, edgecolor="white", linewidth=1))

                # Show supporting read count
                support = info["support"]
                if support > 0:
                    ax.text(j, y, str(support), ha="center", va="center",
                            fontsize=10, fontweight="bold", color="white" if conf in ["high", "medium"] else "black")
            else:
                ax.add_patch(plt.Rectangle(
                    (j - 0.4, y - 0.4), 0.8, 0.8,
                    facecolor=colors_map["none"], edgecolor="white", linewidth=1))

    # Add vertical lines between patients (pre|post pairs)
    for k in range(1, len(patients)):
        ax.axvline(x=k * 2 - 0.5, color="#BDBDBD", linewidth=1.5, linestyle="-")

    ax.set_xlim(-0.5, n_cols - 0.5)
    ax.set_ylim(-0.5, n_fusions - 0.5)
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(columns, fontsize=16, fontweight="bold", rotation=45, ha="right")
    ax.set_yticks(range(n_fusions))
    ax.set_yticklabels(reversed(sorted_fusions), fontsize=14, fontstyle="italic")
    ax.set_title("Gene Fusions: Pre-treatment vs Post-treatment RNA-seq\n(High & Medium Confidence)",
                 fontsize=16, fontweight="bold", pad=15)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Legend
    legend_patches = [
        mpatches.Patch(facecolor=colors_map["high"], edgecolor="white", label="High confidence"),
        mpatches.Patch(facecolor=colors_map["medium"], edgecolor="white", label="Medium confidence"),
        mpatches.Patch(facecolor=colors_map["low"], edgecolor="white", label="Low confidence"),
        mpatches.Patch(facecolor=colors_map["none"], edgecolor="#BDBDBD", label="Not detected"),
    ]
    fig.legend(handles=legend_patches, loc="lower center", ncol=4,
               fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.02))

    fig_dir = f"{RESULTS}/WES_BulKrna Intergrate"
    fig.savefig(f"{fig_dir}/figure_3i_V4.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{fig_dir}/figure_3i_V4.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"\nSaved: {fig_dir}/figure_3i_V4.png")
    print(f"Saved: {fig_dir}/figure_3i_V4.pdf")

    results_volume.commit()
    print("[OK] Results committed")

    return {"status": "success", "total_fusions": len(fusion_freq), "displayed": len(sorted_fusions)}


# =============================================================================
# CLI ENTRYPOINT
# =============================================================================
@app.local_entrypoint()
def main(step: str = "all"):
    """Gene Fusion Calling + Figure 3i Generation.

    Args:
        step: all | call | plot
    """
    if step in ("all", "call"):
        # Step 1: Call fusions in batches of 4 to avoid timeout
        print(f"\n{'='*70}")
        print("STEP 1: ARRIBA FUSION CALLING (12 samples, batches of 4)")
        print(f"{'='*70}")

        all_jobs = []
        for patient, info in SAMPLES.items():
            for tp in ["pre", "post"]:
                all_jobs.append((patient, tp, info[tp]))

        batch_size = 4
        for batch_start in range(0, len(all_jobs), batch_size):
            batch = all_jobs[batch_start:batch_start + batch_size]
            batch_num = batch_start // batch_size + 1
            print(f"\n  --- Batch {batch_num} ({len(batch)} samples) ---")

            handles = []
            for patient, tp, cohp_id in batch:
                sample_label = f"{patient}_{tp}"
                print(f"  Spawning: {sample_label} ({cohp_id})")
                h = call_fusions.spawn(patient, tp, cohp_id)
                handles.append((sample_label, h))

            for label, h in handles:
                result = h.get()
                status = result.get("status", "unknown")
                if status == "success":
                    print(f"  [OK] {label}: {result.get('n_fusions', 0)} fusions, {result.get('elapsed_min', '?')} min")
                elif status == "skipped":
                    print(f"  [SKIP] {label}")
                else:
                    print(f"  [FAIL] {label}: {result}")

    if step in ("all", "plot"):
        # Step 2: Generate Figure 3i
        print(f"\n{'='*70}")
        print("STEP 2: GENERATING FIGURE 3i")
        print(f"{'='*70}")

        result = generate_figure_3i.remote()
        print(f"  Result: {result}")

    print(f"\n{'='*70}")
    print("FUSION CALLING PIPELINE COMPLETE")
    print(f"{'='*70}")
