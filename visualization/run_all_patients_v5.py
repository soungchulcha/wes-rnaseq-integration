"""Generate all patients gene fusion list-V5: A4 landscape, no gap between panels.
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
RNASEQ_BASE = f"{RESULTS}/WES_BulKrna Intergrate/_rnaseq"

IMM_SAMPLES = {
    "Patient_1": "COHP_68595", "Patient_2": "COHP_68565",
    "Patient_3": "COHP_68568", "Patient_4": "COHP_68571",
    "Patient_8": "COHP_68598", "Patient_9": "COHP_68574",
}

PATIENT_FUSIONS = {
    "Patient_1": [
        {"gene1":"FOSB","gene2":"PPM1N","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr19:45499949"},
        {"gene1":"FOSB","gene2":"RTN2","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr19:45488777"},
        {"gene1":"RND1","gene2":"DDX23","cohp_id":"COHP_68593","bp1":"chr12:48864783","bp2":"chr12:48845782"},
        {"gene1":"OAZ1","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr17:16381902"},
        {"gene1":"ENSG00000273734","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr17:16381902"},
        {"gene1":"FOSB","gene2":"UBB","cohp_id":"COHP_68593","bp1":"chr19:45468712","bp2":"chr17:16381902"},
        {"gene1":"CPED1","gene2":"CPED1","cohp_id":"COHP_68593","bp1":"chr7:121265247","bp2":"chr7:121280173"},
        {"gene1":"OAZ1","gene2":"REXO1","cohp_id":"COHP_68593","bp1":"chr19:2269744","bp2":"chr19:1828631"},
        {"gene1":"ODF2L","gene2":"CANX","cohp_id":"COHP_68594","bp1":"chr1:86376595","bp2":"chr5:179723663"},
        {"gene1":"LSR","gene2":"C15orf39","cohp_id":"COHP_68594","bp1":"chr19:35250659","bp2":"chr15:75205999"},
    ],
    "Patient_2": [
        {"gene1":"RNU6-556P","gene2":"SGCD","cohp_id":"COHP_68564","bp1":"chr5:156819833","bp2":"chr5:156761410"},
        {"gene1":"PRKCI","gene2":"IGKJ4","cohp_id":"COHP_68564","bp1":"chr3:170282230","bp2":"chr2:88860923"},
        {"gene1":"RNU6-1006P","gene2":"MYO3B","cohp_id":"COHP_68564","bp1":"chr2:170142274","bp2":"chr2:170199208"},
        {"gene1":"CIITA","gene2":"SNN","cohp_id":"COHP_68564","bp1":"chr16:10941307","bp2":"chr16:11675975"},
        {"gene1":"DEXI","gene2":"SNN","cohp_id":"COHP_68564","bp1":"chr16:10941307","bp2":"chr16:11675975"},
        {"gene1":"ANO9","gene2":"CLK2","cohp_id":"COHP_68564","bp1":"chr11:428015","bp2":"chr1:155274718"},
        {"gene1":"RBFOX2","gene2":"KRR1","cohp_id":"COHP_68563","bp1":"chr22:35805004","bp2":"chr12:75495834"},
    ],
    "Patient_3": [
        {"gene1":"ENSG00000290928","gene2":"CRLF3","cohp_id":"COHP_68566","bp1":"chr17:30769965","bp2":"chr17:30773497"},
        {"gene1":"SUZ12P1","gene2":"CRLF3","cohp_id":"COHP_68566","bp1":"chr17:30769965","bp2":"chr17:30773497"},
        {"gene1":"LINC01507","gene2":"NPAP1P4","cohp_id":"COHP_68566","bp1":"chr9:80034398","bp2":"chr9:80448047"},
        {"gene1":"BCL2L11","gene2":"PTMA","cohp_id":"COHP_68567","bp1":"chr2:111121188","bp2":"chr2:231711348"},
        {"gene1":"NCOR2","gene2":"UBC","cohp_id":"COHP_68567","bp1":"chr12:124326191","bp2":"chr12:124913774"},
        {"gene1":"GUSBP1","gene2":"NAIP","cohp_id":"COHP_68567","bp1":"chr5:21502203","bp2":"chr5:71003857"},
        {"gene1":"ENSG00000289707","gene2":"ENSG00000254488","cohp_id":"COHP_68567","bp1":"chrY:21228459","bp2":"chrY:21122657"},
        {"gene1":"TARS3","gene2":"TM2D3","cohp_id":"COHP_68567","bp1":"chr15:101684075","bp2":"chr15:101624771"},
        {"gene1":"PLEKHG1","gene2":"PNRC1","cohp_id":"COHP_68567","bp1":"chr6:150600017","bp2":"chr6:89083753"},
        {"gene1":"SF1","gene2":"SF3B1","cohp_id":"COHP_68567","bp1":"chr11:64776498","bp2":"chr2:197418588"},
        {"gene1":"OAZ1","gene2":"SF1","cohp_id":"COHP_68567","bp1":"chr19:2269744","bp2":"chr11:64776626"},
        {"gene1":"SELENON","gene2":"ENSG00000290823","cohp_id":"COHP_68567","bp1":"chr1:25815723","bp2":"chr15:101966068"},
        {"gene1":"ENSG00000274265","gene2":"ENSG00000290790","cohp_id":"COHP_68567","bp1":"chr1:149176250","bp2":"chr1:149706350"},
    ],
    "Patient_4": [
        {"gene1":"C11orf58","gene2":"VAMP1","cohp_id":"COHP_68570","bp1":"chr11:16748158","bp2":"chr12:6470041"},
    ],
    "Patient_8": [
        {"gene1":"NAPG","gene2":"FEZ2","cohp_id":"COHP_68596","bp1":"chr18:10526158","bp2":"chr2:36581431"},
    ],
    "Patient_9": [
        {"gene1":"WDR26","gene2":"WDR26","cohp_id":"COHP_68572","bp1":"chr1:224434205","bp2":"chr1:224434213"},
        {"gene1":"SUPT6H","gene2":"SLC4A4","cohp_id":"COHP_68573","bp1":"chr17:28662342","bp2":"chr4:71339370"},
        {"gene1":"UTRN","gene2":"PDSS2","cohp_id":"COHP_68573","bp1":"chr6:144577288","bp2":"chr6:107274128"},
        {"gene1":"TNRC6B","gene2":"EP300","cohp_id":"COHP_68573","bp1":"chr22:40044998","bp2":"chr22:41170417"},
        {"gene1":"LINC-PINT","gene2":"UBB","cohp_id":"COHP_68572","bp1":"chr7:131107720","bp2":"chr17:16381902"},
        {"gene1":"NSF","gene2":"LRRC37A2","cohp_id":"COHP_68573","bp1":"chr17:46704854","bp2":"chr17:46517362"},
    ],
}

MAX_PER_PAGE = 8  # A4 landscape fits up to 8 fusions (4 cols x 2 rows)

app = modal.App("all-patients-v5")

img = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget","build-essential","zlib1g-dev","libbz2-dev","liblzma-dev","libcurl4-openssl-dev","libncurses-dev")
    .run_commands(
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("numpy","matplotlib","pysam","scipy")
)


@app.function(image=img, volumes={REF_DIR: ref_volume, RESULTS: results_volume},
              timeout=3600*3, memory=32768, cpu=8)
def generate_all():
    import numpy as np
    import pysam
    from scipy.interpolate import make_interp_spline
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    import math

    out_dir = f"{RESULTS}/WES_BulKrna Intergrate/fusion_diagrams"
    os.makedirs(out_dir, exist_ok=True)

    # Parse GTF
    target_genes = set()
    for patient, fusions in PATIENT_FUSIONS.items():
        for f in fusions:
            target_genes.add(f["gene1"]); target_genes.add(f["gene2"])

    print("Parsing GTF...")
    gene_exons = {}
    with open(GTF) as gtf:
        for line in gtf:
            if line.startswith("#"): continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "exon": continue
            attrs = fields[8]
            if 'gene_type "protein_coding"' not in attrs and 'gene_type "lncRNA"' not in attrs: continue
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

    def get_gene_covs(bam, gene, bp_chrom, bp_pos):
        if gene in gene_exons:
            covs = [get_cov(bam, gene_exons[gene]["chrom"], s, e) for s,e,_ in gene_exons[gene]["exons"]]
            chrom = gene_exons[gene]["chrom"]
            return covs, chrom
        else:
            covs = []
            for i in range(10):
                s = bp_pos - 5000 + i * 1000
                covs.append(get_cov(bam, bp_chrom, max(1, s), s + 1000))
            return covs, bp_chrom

    def find_bp_index(gene, bp_pos):
        if gene not in gene_exons: return 5
        for i, (s, e, _) in enumerate(gene_exons[gene]["exons"]):
            if s <= bp_pos <= e: return i
            if s > bp_pos: return i
        return len(gene_exons[gene]["exons"])

    def smooth(x, y, n=200):
        if len(x) < 4: return np.array(x, dtype=float), np.array(y, dtype=float)
        try:
            xa, ya = np.array(x, dtype=float), np.array(y, dtype=float)
            xs = np.linspace(xa.min(), xa.max(), n)
            spl = make_interp_spline(xa, ya, k=min(3, len(x)-1))
            ys = np.maximum(spl(xs), 0)
            return xs, ys
        except:
            return np.array(x, dtype=float), np.array(y, dtype=float)

    def draw_panel(ax, x_sm, cov_sm, norm_sm, bp_x, gene_name, chr_num,
                   is_top, color_fill, color_line, color_text):
        if is_top:
            mask_l = x_sm <= bp_x
            ax.fill_between(x_sm[mask_l], 0, cov_sm[mask_l], color=color_fill, alpha=0.6, linewidth=0)
            ax.plot(x_sm[mask_l], cov_sm[mask_l], color=color_line, linewidth=2, alpha=0.9)
            mask_r = x_sm >= bp_x
            ax.fill_between(x_sm[mask_r], 0, norm_sm[mask_r], color="#D1D5DB", alpha=0.6, linewidth=0)
            ax.plot(x_sm[mask_r], norm_sm[mask_r], color="#9CA3AF", linewidth=1.5, alpha=0.8)
        else:
            mask_l = x_sm <= bp_x
            ax.fill_between(x_sm[mask_l], 0, norm_sm[mask_l], color="#D1D5DB", alpha=0.6, linewidth=0)
            ax.plot(x_sm[mask_l], norm_sm[mask_l], color="#9CA3AF", linewidth=1.5, alpha=0.8)
            mask_r = x_sm >= bp_x
            ax.fill_between(x_sm[mask_r], 0, cov_sm[mask_r], color=color_fill, alpha=0.6, linewidth=0)
            ax.plot(x_sm[mask_r], cov_sm[mask_r], color=color_line, linewidth=2, alpha=0.9)

        ax.axvline(bp_x, color="#333", linewidth=1.5, linestyle="--", alpha=0.7)
        max_val = max(max(cov_sm), max(norm_sm)) if max(norm_sm) > 0 else max(cov_sm)
        if max_val == 0: max_val = 1

        if is_top:
            ax.text(bp_x/2, max_val*1.05, gene_name, ha="center", va="bottom",
                   fontsize=8, fontweight="bold", color=color_text, fontstyle="italic")
            ax.text(bp_x-0.01, max_val*0.85, chr_num, ha="right", va="center",
                   fontsize=7, fontweight="bold", color=color_text)
        else:
            ax.text((bp_x+1)/2, max_val*1.05, gene_name, ha="center", va="bottom",
                   fontsize=8, fontweight="bold", color=color_text, fontstyle="italic")
            ax.text(bp_x+0.01, max_val*0.85, chr_num, ha="left", va="center",
                   fontsize=7, fontweight="bold", color=color_text)

        ax.set_xlim(0, 1)
        ax.set_ylim(0, max_val * 1.2)
        ax.set_xticks([]); ax.set_xticklabels([])
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(1.0)
        ax.tick_params(axis="y", labelsize=6)
        ax.tick_params(axis="x", length=0)

    bam_cache = {}
    def get_bam(path):
        if path not in bam_cache:
            if os.path.exists(path): bam_cache[path] = pysam.AlignmentFile(path, "rb")
            else: return None
        return bam_cache[path]

    # Process each patient
    for patient, fusions in PATIENT_FUSIONS.items():
        num = patient.replace("Patient_", "")
        imm_cohp = IMM_SAMPLES.get(patient, "")
        n_fusions = len(fusions)

        print(f"\n{'='*70}")
        print(f"{patient}: {n_fusions} fusions")
        print(f"{'='*70}")

        # Pre-compute coverage data
        fusion_data = []
        for fusion in fusions:
            g1, g2 = fusion["gene1"], fusion["gene2"]
            bp1_chrom, bp1_pos = fusion["bp1"].split(":"); bp1_pos = int(bp1_pos)
            bp2_chrom, bp2_pos = fusion["bp2"].split(":"); bp2_pos = int(bp2_pos)
            tumor_bam = get_bam(f"{RNASEQ_BASE}/{fusion['cohp_id']}/rna.sorted.bam")
            imm_bam = get_bam(f"{RNASEQ_BASE}/{imm_cohp}/rna.sorted.bam") if imm_cohp else None
            if not tumor_bam:
                print(f"  {g1}--{g2}: BAM not found, skipping"); continue
            g1_tumor, g1_chrom = get_gene_covs(tumor_bam, g1, bp1_chrom, bp1_pos)
            g2_tumor, g2_chrom = get_gene_covs(tumor_bam, g2, bp2_chrom, bp2_pos)
            g1_normal = [0]*len(g1_tumor); g2_normal = [0]*len(g2_tumor)
            if imm_bam:
                g1_normal, _ = get_gene_covs(imm_bam, g1, bp1_chrom, bp1_pos)
                g2_normal, _ = get_gene_covs(imm_bam, g2, bp2_chrom, bp2_pos)
            fusion_data.append({
                "g1": g1, "g2": g2,
                "g1_tumor": g1_tumor, "g2_tumor": g2_tumor,
                "g1_normal": g1_normal, "g2_normal": g2_normal,
                "g1_chrom": g1_chrom, "g2_chrom": g2_chrom,
                "bp1_idx": find_bp_index(g1, bp1_pos),
                "bp2_idx": find_bp_index(g2, bp2_pos),
            })
            print(f"  {g1}--{g2}: OK")

        if not fusion_data:
            print(f"  No data, skipping"); continue

        # Split into pages (max 8 per A4 landscape = 4 cols x 2 rows)
        pages = []
        for i in range(0, len(fusion_data), MAX_PER_PAGE):
            pages.append(fusion_data[i:i+MAX_PER_PAGE])

        for page_idx, page_data in enumerate(pages):
            n_on_page = len(page_data)
            N_COLS = min(4, n_on_page)
            N_ROWS = math.ceil(n_on_page / N_COLS)

            if len(pages) == 1:
                fname = f"Patient_{num}_gene fusion list-V5"
            else:
                fname = f"Patient_{num}_gene fusion list({page_idx+1})-V5"

            print(f"  Page {page_idx+1}/{len(pages)}: {n_on_page} fusions -> {fname}")

            # A4 landscape
            fig = plt.figure(figsize=(11.69, 8.27))
            gs_outer = GridSpec(N_ROWS, N_COLS, figure=fig,
                               hspace=0.45, wspace=0.3,
                               top=0.92, bottom=0.05, left=0.06, right=0.98)

            for f_idx, fd in enumerate(page_data):
                row = f_idx // N_COLS
                col = f_idx % N_COLS

                gs_inner = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_outer[row, col], hspace=0)
                ax_top = fig.add_subplot(gs_inner[0])
                ax_bot = fig.add_subplot(gs_inner[1])

                g1, g2 = fd["g1"], fd["g2"]
                n1, n2 = len(fd["g1_tumor"]), len(fd["g2_tumor"])
                chr1 = fd["g1_chrom"].replace("chr", "")
                chr2 = fd["g2_chrom"].replace("chr", "")

                if n1 > 0:
                    x1 = np.linspace(0, 1, n1)
                    x1_sm, g1_tum_sm = smooth(x1, fd["g1_tumor"])
                    _, g1_norm_sm = smooth(x1, fd["g1_normal"])
                    bp_x1 = fd["bp1_idx"] / max(n1, 1)
                    draw_panel(ax_top, x1_sm, g1_tum_sm, g1_norm_sm, bp_x1,
                              g1, chr1, is_top=True,
                              color_fill="#93C5FD", color_line="#2563EB", color_text="#2563EB")

                if n2 > 0:
                    x2 = np.linspace(0, 1, n2)
                    x2_sm, g2_tum_sm = smooth(x2, fd["g2_tumor"])
                    _, g2_norm_sm = smooth(x2, fd["g2_normal"])
                    bp_x2 = fd["bp2_idx"] / max(n2, 1)
                    draw_panel(ax_bot, x2_sm, g2_tum_sm, g2_norm_sm, bp_x2,
                              g2, chr2, is_top=False,
                              color_fill="#FCA5A5", color_line="#DC2626", color_text="#DC2626")

                ax_top.set_title(f"{g1}\u2013{g2}", fontsize=9, fontweight="bold", pad=3)
                ax_top.set_ylabel("Cov", fontsize=7)
                ax_bot.set_ylabel("Cov", fontsize=7)
                if row == N_ROWS - 1:
                    ax_bot.set_xlabel("Exons", fontsize=7)

            fig.suptitle(f"Patient {num} \u2014 Gene Fusion List", fontsize=16, fontweight="bold")

            fig.savefig(f"{out_dir}/{fname}.png", dpi=300, bbox_inches="tight", facecolor="white")
            fig.savefig(f"{out_dir}/{fname}.pdf", bbox_inches="tight", facecolor="white")
            plt.close(fig)
            print(f"    Saved: {fname}")

    for b in bam_cache.values(): b.close()

    results_volume.commit()
    print(f"\n{'='*70}")
    print("ALL PATIENT FUSION LISTS V5 COMPLETE")
    print(f"{'='*70}")
    return {"status": "success"}


@app.local_entrypoint()
def main():
    result = generate_all.remote()
    print(f"Result: {result}")
