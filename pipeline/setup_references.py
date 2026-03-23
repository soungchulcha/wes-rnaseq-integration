"""Download and index reference genome + annotation files for WES/RNA-seq pipeline.

One-time setup. Downloads GATK resource bundle files from Google Cloud and
builds BWA-MEM2 + STAR indices on Modal.

Usage:
    modal run setup_references.py --step download   # Download reference files
    modal run setup_references.py --step bwa-index  # Build BWA-MEM2 index
    modal run setup_references.py --step star-index  # Build STAR genome index
    modal run setup_references.py --step all         # Do everything
    modal run setup_references.py --step check       # Verify all files exist
"""

import modal
import os
import sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

# ─── Inline config (avoids import issues on Modal remote containers) ────────
REF_VOLUME_NAME = "reference-genome"
REF_DIR = "/ref"
ref_volume = modal.Volume.from_name(REF_VOLUME_NAME, create_if_missing=True)

app = modal.App("setup-references")

# Image with all download tools
setup_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget", "curl", "unzip", "tabix")
)

# Image with BWA-MEM2 + samtools for indexing
bwa_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install(
        "wget", "curl", "build-essential", "zlib1g-dev", "libbz2-dev",
        "liblzma-dev", "libcurl4-openssl-dev", "autoconf", "git",
    )
    .run_commands(
        # Install samtools
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
        # Install BWA-MEM2
        "wget -q https://github.com/bwa-mem2/bwa-mem2/releases/download/v2.2.1/bwa-mem2-2.2.1_x64-linux.tar.bz2",
        "tar xjf bwa-mem2-2.2.1_x64-linux.tar.bz2",
        "cp bwa-mem2-2.2.1_x64-linux/bwa-mem2* /usr/local/bin/",
        "rm -rf bwa-mem2-2.2.1*",
    )
)

# Image with STAR for genome index generation
star_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget")
    .run_commands(
        # Use pre-compiled static binary
        "wget -q https://github.com/alexdobin/STAR/releases/download/2.7.11b/STAR_2.7.11b.zip",
        "apt-get update && apt-get install -y unzip && unzip STAR_2.7.11b.zip",
        "cp STAR_2.7.11b/Linux_x86_64_static/STAR /usr/local/bin/",
        "rm -rf STAR_2.7.11b* STAR_2.7.11b.zip",
    )
)

# ─── GATK Resource Bundle URLs (Google Cloud public bucket) ──────────────────
GATK_BUNDLE = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"
GENCODE_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"

REFERENCE_FILES = {
    "Homo_sapiens_assembly38.fasta": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.fasta",
    "Homo_sapiens_assembly38.fasta.fai": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.fasta.fai",
    "Homo_sapiens_assembly38.dict": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.dict",
    "Homo_sapiens_assembly38.dbsnp138.vcf": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.dbsnp138.vcf",
    "Homo_sapiens_assembly38.dbsnp138.vcf.idx": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.dbsnp138.vcf.idx",
    "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz": f"{GATK_BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz",
    "Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi": f"{GATK_BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi",
    "Homo_sapiens_assembly38.known_indels.vcf.gz": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.known_indels.vcf.gz",
    "Homo_sapiens_assembly38.known_indels.vcf.gz.tbi": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi",
    # gnomAD and PON are in the gatk-best-practices bucket
    "af-only-gnomad.hg38.vcf.gz": "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz",
    "af-only-gnomad.hg38.vcf.gz.tbi": "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz.tbi",
    "1000g_pon.hg38.vcf.gz": "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz",
    "1000g_pon.hg38.vcf.gz.tbi": "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz.tbi",
}


# ─── Download Reference Files ────────────────────────────────────────────────
@app.function(
    image=setup_image,
    volumes={REF_DIR: ref_volume},
    timeout=3600 * 6,  # 6 hours
    memory=8192,
    cpu=4.0,
)
def download_references():
    """Download GATK resource bundle + GENCODE annotation."""
    import subprocess

    hg38_dir = f"{REF_DIR}/hg38"
    os.makedirs(hg38_dir, exist_ok=True)

    print("=" * 70)
    print("DOWNLOADING REFERENCE FILES")
    print("=" * 70)

    for filename, url in REFERENCE_FILES.items():
        dest = f"{hg38_dir}/{filename}"
        if os.path.exists(dest) and os.path.getsize(dest) > 1000:
            size_mb = os.path.getsize(dest) / (1024 ** 2)
            print(f"  SKIP (exists): {filename} ({size_mb:.1f} MB)")
            continue

        # Remove any empty/broken previous download
        if os.path.exists(dest):
            os.remove(dest)

        print(f"\n  Downloading: {filename}")
        print(f"  URL: {url}")

        # Use curl with -f to fail on HTTP errors
        result = subprocess.run(
            ["curl", "-fL", "--retry", "3", "--retry-delay", "5", "-o", dest, url],
            capture_output=True, text=True,
        )
        if result.returncode != 0:
            print(f"  CURL FAILED (rc={result.returncode}): {result.stderr[:500]}")
            # Try wget as fallback
            result = subprocess.run(
                ["wget", "--no-verbose", "-O", dest, url],
                capture_output=True, text=True,
            )
            if result.returncode != 0:
                print(f"  WGET ALSO FAILED: {result.stderr[:500]}")
                if os.path.exists(dest):
                    os.remove(dest)
                continue

        if os.path.exists(dest):
            size_mb = os.path.getsize(dest) / (1024 ** 2)
            if size_mb < 0.001:
                print(f"  WARNING: File is empty/tiny ({size_mb:.4f} MB) — removing")
                os.remove(dest)
            else:
                print(f"  OK: {size_mb:.1f} MB")

    # Download GENCODE GTF
    gtf_gz = f"{hg38_dir}/gencode.v44.annotation.gtf.gz"
    gtf = f"{hg38_dir}/gencode.v44.annotation.gtf"

    if os.path.exists(gtf) and os.path.getsize(gtf) > 0:
        print(f"\n  SKIP (exists): gencode.v44.annotation.gtf")
    else:
        print(f"\n  Downloading: GENCODE v44 GTF")
        subprocess.run(["wget", "-q", "-O", gtf_gz, GENCODE_URL])
        subprocess.run(["gunzip", "-f", gtf_gz])
        if os.path.exists(gtf):
            size_mb = os.path.getsize(gtf) / (1024 ** 2)
            print(f"  OK: {size_mb:.1f} MB")

    # Commit volume
    print("\nCommitting volume...")
    ref_volume.commit()
    print("[OK] Reference files downloaded")

    # List all files
    print(f"\n{'=' * 70}")
    print("FILES IN REFERENCE VOLUME:")
    print(f"{'=' * 70}")
    total = 0
    for f in sorted(os.listdir(hg38_dir)):
        fp = os.path.join(hg38_dir, f)
        if os.path.isfile(fp):
            size = os.path.getsize(fp)
            total += size
            if size >= 1024 ** 3:
                print(f"  {f} ({size / 1024**3:.2f} GB)")
            else:
                print(f"  {f} ({size / 1024**2:.1f} MB)")

    print(f"\nTotal: {total / 1024**3:.2f} GB")
    return {"status": "success", "total_gb": round(total / 1024**3, 2)}


# ─── Build BWA-MEM2 Index ────────────────────────────────────────────────────
@app.function(
    image=bwa_image,
    volumes={REF_DIR: ref_volume},
    timeout=3600 * 6,
    memory=65536,  # 64 GB — BWA indexing needs lots of RAM
    cpu=8.0,
)
def build_bwa_index():
    """Build BWA-MEM2 index from hg38 reference."""
    import subprocess
    import time

    fasta = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"

    # Check if index already exists
    idx_file = f"{fasta}.bwt.2bit.64"
    if os.path.exists(idx_file) and os.path.getsize(idx_file) > 0:
        print(f"BWA-MEM2 index already exists: {idx_file}")
        print(f"Size: {os.path.getsize(idx_file) / 1024**3:.2f} GB")
        return {"status": "skipped", "reason": "index exists"}

    if not os.path.exists(fasta):
        print(f"ERROR: Reference FASTA not found: {fasta}")
        print("Run --step download first")
        return {"status": "error", "reason": "FASTA not found"}

    print("=" * 70)
    print("BUILDING BWA-MEM2 INDEX")
    print(f"Reference: {fasta}")
    print(f"Size: {os.path.getsize(fasta) / 1024**3:.2f} GB")
    print("This will take ~1 hour and use ~40GB RAM")
    print("=" * 70)

    start = time.time()
    result = subprocess.run(
        ["bwa-mem2", "index", fasta],
        capture_output=True, text=True,
    )
    elapsed = (time.time() - start) / 60

    if result.returncode != 0:
        print(f"ERROR: {result.stderr[:2000]}")
        return {"status": "error", "stderr": result.stderr[:2000]}

    print(f"\nBWA-MEM2 indexing completed in {elapsed:.1f} minutes")

    # Verify index files
    for ext in [".bwt.2bit.64", ".0123", ".amb", ".ann", ".pac"]:
        f = fasta + ext
        if os.path.exists(f):
            print(f"  {os.path.basename(f)}: {os.path.getsize(f) / 1024**3:.2f} GB")
        else:
            print(f"  MISSING: {ext}")

    ref_volume.commit()
    print("[OK] BWA-MEM2 index committed to volume")
    return {"status": "success", "elapsed_min": round(elapsed, 1)}


# ─── Build STAR Genome Index ─────────────────────────────────────────────────
@app.function(
    image=star_image,
    volumes={REF_DIR: ref_volume},
    timeout=3600 * 4,
    memory=65536,  # 64 GB — STAR genome generation needs ~32GB
    cpu=16.0,
)
def build_star_index():
    """Build STAR genome index from hg38 reference + GENCODE GTF."""
    import subprocess
    import time

    fasta = f"{REF_DIR}/hg38/Homo_sapiens_assembly38.fasta"
    gtf = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
    star_dir = f"{REF_DIR}/star_index"

    # Check if index already exists
    sa_file = f"{star_dir}/SA"
    if os.path.exists(sa_file) and os.path.getsize(sa_file) > 0:
        print(f"STAR index already exists: {star_dir}")
        print(f"SA size: {os.path.getsize(sa_file) / 1024**3:.2f} GB")
        return {"status": "skipped", "reason": "index exists"}

    if not os.path.exists(fasta):
        return {"status": "error", "reason": "FASTA not found — run --step download first"}
    if not os.path.exists(gtf):
        return {"status": "error", "reason": "GTF not found — run --step download first"}

    os.makedirs(star_dir, exist_ok=True)

    print("=" * 70)
    print("BUILDING STAR GENOME INDEX")
    print(f"Reference: {fasta}")
    print(f"GTF: {gtf}")
    print(f"Output: {star_dir}")
    print("This will take ~45 minutes and use ~32GB RAM")
    print("=" * 70)

    start = time.time()
    result = subprocess.run(
        [
            "STAR",
            "--runMode", "genomeGenerate",
            "--runThreadN", "16",
            "--genomeDir", star_dir,
            "--genomeFastaFiles", fasta,
            "--sjdbGTFfile", gtf,
            "--sjdbOverhang", "100",
        ],
        capture_output=True, text=True,
    )
    elapsed = (time.time() - start) / 60

    if result.returncode != 0:
        print(f"ERROR: {result.stderr[:2000]}")
        return {"status": "error", "stderr": result.stderr[:2000]}

    print(f"\nSTAR indexing completed in {elapsed:.1f} minutes")

    # List output
    for f in sorted(os.listdir(star_dir)):
        fp = os.path.join(star_dir, f)
        size = os.path.getsize(fp)
        if size >= 1024 ** 3:
            print(f"  {f}: {size / 1024**3:.2f} GB")
        elif size >= 1024 ** 2:
            print(f"  {f}: {size / 1024**2:.1f} MB")
        else:
            print(f"  {f}: {size / 1024:.1f} KB")

    ref_volume.commit()
    print("[OK] STAR index committed to volume")
    return {"status": "success", "elapsed_min": round(elapsed, 1)}


# ─── Check All References ────────────────────────────────────────────────────
@app.function(
    volumes={REF_DIR: ref_volume},
    timeout=300,
)
def check_references():
    """Verify all required reference files exist."""
    print("=" * 70)
    print("REFERENCE FILE CHECK")
    print("=" * 70)

    hg38_dir = f"{REF_DIR}/hg38"
    star_dir = f"{REF_DIR}/star_index"

    all_ok = True

    # Check GATK bundle files
    print("\nGATK Resource Bundle:")
    for filename in REFERENCE_FILES:
        fp = f"{hg38_dir}/{filename}"
        if os.path.exists(fp) and os.path.getsize(fp) > 0:
            size = os.path.getsize(fp)
            if size >= 1024 ** 3:
                print(f"  OK  {filename} ({size / 1024**3:.2f} GB)")
            else:
                print(f"  OK  {filename} ({size / 1024**2:.1f} MB)")
        else:
            print(f"  MISSING  {filename}")
            all_ok = False

    # Check GTF
    gtf = f"{hg38_dir}/gencode.v44.annotation.gtf"
    if os.path.exists(gtf) and os.path.getsize(gtf) > 0:
        print(f"\n  OK  gencode.v44.annotation.gtf ({os.path.getsize(gtf) / 1024**2:.1f} MB)")
    else:
        print(f"\n  MISSING  gencode.v44.annotation.gtf")
        all_ok = False

    # Check BWA-MEM2 index
    print("\nBWA-MEM2 Index:")
    fasta = f"{hg38_dir}/Homo_sapiens_assembly38.fasta"
    for ext in [".bwt.2bit.64", ".0123", ".amb", ".ann", ".pac"]:
        fp = fasta + ext
        if os.path.exists(fp) and os.path.getsize(fp) > 0:
            print(f"  OK  {os.path.basename(fp)} ({os.path.getsize(fp) / 1024**3:.2f} GB)")
        else:
            print(f"  MISSING  {os.path.basename(fp)}")
            all_ok = False

    # Check STAR index
    print("\nSTAR Index:")
    if os.path.exists(star_dir):
        sa = f"{star_dir}/SA"
        if os.path.exists(sa):
            print(f"  OK  STAR index ({os.path.getsize(sa) / 1024**3:.2f} GB SA)")
        else:
            print(f"  MISSING  STAR SA file")
            all_ok = False
    else:
        print(f"  MISSING  star_index directory")
        all_ok = False

    print(f"\n{'=' * 70}")
    if all_ok:
        print("ALL REFERENCES READY")
    else:
        print("SOME FILES MISSING — run setup steps first")
    print(f"{'=' * 70}")

    return {"all_ok": all_ok}


# ─── CLI Entrypoint ──────────────────────────────────────────────────────────
@app.local_entrypoint()
def main(step: str = "check"):
    """Setup reference genome and indices.

    Args:
        step: download | bwa-index | star-index | all | check
    """
    if step == "download":
        result = download_references.remote()
        print(f"\nResult: {result}")

    elif step == "bwa-index":
        result = build_bwa_index.remote()
        print(f"\nResult: {result}")

    elif step == "star-index":
        result = build_star_index.remote()
        print(f"\nResult: {result}")

    elif step == "all":
        print("Step 1/3: Downloading reference files...")
        r1 = download_references.remote()
        print(f"  -> {r1}")

        print("\nStep 2/3: Building BWA-MEM2 index...")
        r2 = build_bwa_index.remote()
        print(f"  -> {r2}")

        print("\nStep 3/3: Building STAR genome index...")
        r3 = build_star_index.remote()
        print(f"  -> {r3}")

        print("\nVerifying...")
        check_references.remote()

    elif step == "check":
        check_references.remote()

    else:
        print(f"Unknown step: {step}")
        print("Valid steps: download, bwa-index, star-index, all, check")
