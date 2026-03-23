#!/usr/bin/env python3
"""Compare CNV profiles between PR and SD response groups."""
import sys
import os
import pandas as pd
import numpy as np

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

DATA_DIR = r"C:\Users\gabri\AppData\Local\Temp\cnv_viz"

PR_PATIENTS = ["Patient_5", "Patient_7", "Patient_9"]  # Partial Response
SD_PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_8"]  # Stable Disease

ALL_PATIENTS = PR_PATIENTS + SD_PATIENTS

CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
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

CENTROMERES = {
    "chr1": 123400000, "chr2": 93900000, "chr3": 91000000,
    "chr4": 50000000, "chr5": 48800000, "chr6": 59800000,
    "chr7": 60100000, "chr8": 45200000, "chr9": 43000000,
    "chr10": 39800000, "chr11": 53400000, "chr12": 35500000,
    "chr13": 17700000, "chr14": 17200000, "chr15": 19000000,
    "chr16": 36800000, "chr17": 25100000, "chr18": 18500000,
    "chr19": 26200000, "chr20": 28100000, "chr21": 12000000,
    "chr22": 15000000, "chrX": 61000000,
}

LPL_GENES = [
    "MYD88", "CXCR4", "NOTCH2", "BCL6", "TP53", "TNFAIP3", "BCLAF1",
    "IBTK", "ETV6", "BTG1", "LYN", "MAP3K14", "ARID1A", "KMT2D",
    "CREBBP", "EP300", "EZH2", "NF1", "ATM", "PTEN", "RB1", "CDKN2A",
    "PIK3CA", "KRAS", "NRAS", "BRAF", "JAK2", "STAT3", "NOTCH1",
    "FBXW7", "BRCA2", "CDK6", "CCND1", "FGFR1", "FGFR2", "FGFR3",
    "ALK", "ROS1", "ERBB2", "MET", "BCL2",
]


def load_patient(patient):
    pdir = os.path.join(DATA_DIR, patient)
    cns = pd.read_csv(os.path.join(pdir, "tumor.call.cns"), sep="\t")
    cns = cns[cns["chromosome"].isin(CHROM_ORDER)].copy()
    cns["length"] = cns["end"] - cns["start"]

    genes = pd.read_csv(os.path.join(pdir, "gene_level_cna.tsv"), sep="\t")
    cancer = pd.read_csv(os.path.join(pdir, "cancer_gene_cna.tsv"), sep="\t")

    qc_file = os.path.join(pdir, "qc_metrics.tsv")
    qc = pd.read_csv(qc_file, sep="\t") if os.path.exists(qc_file) else pd.DataFrame()

    return cns, genes, cancer, qc


def arm_event(cns, chrom, arm):
    """Return (event_type, loss_frac, gain_frac, weighted_log2)."""
    chrom_segs = cns[cns["chromosome"] == chrom].copy()
    if chrom_segs.empty:
        return "neutral", 0, 0, 0

    cent = CENTROMERES.get(chrom, CHROM_SIZES[chrom] // 2)
    chrom_size = CHROM_SIZES[chrom]

    if arm == "q":
        segs = chrom_segs[chrom_segs["start"] >= cent - 5e6].copy()
        arm_size = chrom_size - cent
    else:
        segs = chrom_segs[chrom_segs["end"] <= cent + 5e6].copy()
        arm_size = cent

    if segs.empty or arm_size == 0:
        return "neutral", 0, 0, 0

    segs["seg_size"] = segs["end"] - segs["start"]
    total = segs["seg_size"].sum()
    wlog2 = (segs["log2"] * segs["seg_size"]).sum() / total if total > 0 else 0

    loss_frac = segs[segs["cn"] < 2]["seg_size"].sum() / arm_size
    gain_frac = segs[segs["cn"] > 2]["seg_size"].sum() / arm_size

    if loss_frac > 0.25:
        return "loss", loss_frac, gain_frac, wlog2
    elif gain_frac > 0.25:
        return "gain", loss_frac, gain_frac, wlog2
    return "neutral", loss_frac, gain_frac, wlog2


def gene_cn(genes_df, gene):
    hit = genes_df[genes_df["gene"] == gene]
    if len(hit) > 0:
        r = hit.iloc[0]
        return int(r["cn"]), float(r["log2"]), r["cn_state"]
    return 2, 0.0, "neutral"


def main():
    print("=" * 90)
    print("DIFFERENTIAL GENOMIC ANALYSIS: PR vs SD RESPONSE GROUPS")
    print("=" * 90)
    print(f"\n  PR (Partial Response):  {', '.join(PR_PATIENTS)}")
    print(f"  SD (Stable Disease):    {', '.join(SD_PATIENTS)}")

    # ── 1. Global metrics ────────────────────────────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("1. GLOBAL GENOMIC METRICS")
    print("=" * 90)

    metrics = {}
    for patient in ALL_PATIENTS:
        cns, genes, cancer, qc = load_patient(patient)
        total_bp = cns["length"].sum()
        frac_altered = cns[cns["cn"] != 2]["length"].sum() / total_bp if total_bp > 0 else 0
        n_gains = int((cns["cn"] > 2).sum())
        n_losses = int((cns["cn"] < 2).sum())
        n_cancer = len(cancer)

        # TMB from QC or VCF
        tmb = 0
        if not qc.empty and "tmb" in qc.columns:
            tmb = float(qc["tmb"].iloc[0])
        else:
            import gzip
            vcf = os.path.join(DATA_DIR, patient, "somatic.filtered.vcf.gz")
            if os.path.exists(vcf):
                count = 0
                with gzip.open(vcf, "rt") as f:
                    for line in f:
                        if not line.startswith("#"):
                            fields = line.split("\t")
                            if len(fields) >= 7 and fields[6] == "PASS":
                                count += 1
                tmb = round(count / 33.0, 2)

        group = "PR" if patient in PR_PATIENTS else "SD"
        metrics[patient] = {
            "group": group,
            "frac_altered": frac_altered,
            "n_gains": n_gains,
            "n_losses": n_losses,
            "n_segments": len(cns),
            "n_cancer_genes": n_cancer,
            "tmb": tmb,
        }

    print(f"\n  {'Patient':<12} {'Group':<6} {'Frac Altered':<14} {'Gains':<8} {'Losses':<8} {'Segments':<10} {'Cancer Genes':<14} {'TMB'}")
    print(f"  {'-'*82}")
    for p in PR_PATIENTS + SD_PATIENTS:
        m = metrics[p]
        print(f"  {p:<12} {m['group']:<6} {m['frac_altered']:<14.1%} {m['n_gains']:<8} {m['n_losses']:<8} {m['n_segments']:<10} {m['n_cancer_genes']:<14} {m['tmb']}")

    # Group averages
    pr_frac = np.mean([metrics[p]["frac_altered"] for p in PR_PATIENTS])
    sd_frac = np.mean([metrics[p]["frac_altered"] for p in SD_PATIENTS])
    pr_tmb = np.mean([metrics[p]["tmb"] for p in PR_PATIENTS])
    sd_tmb = np.mean([metrics[p]["tmb"] for p in SD_PATIENTS])
    pr_cancer = np.mean([metrics[p]["n_cancer_genes"] for p in PR_PATIENTS])
    sd_cancer = np.mean([metrics[p]["n_cancer_genes"] for p in SD_PATIENTS])

    print(f"\n  Group Averages:")
    print(f"    PR: frac_altered={pr_frac:.1%}, TMB={pr_tmb:.1f}, cancer_genes={pr_cancer:.1f}")
    print(f"    SD: frac_altered={sd_frac:.1%}, TMB={sd_tmb:.1f}, cancer_genes={sd_cancer:.1f}")

    # ── 2. Arm-level events ──────────────────────────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("2. ARM-LEVEL CHROMOSOMAL EVENTS (comparing groups)")
    print("=" * 90)

    arms_to_check = [
        ("chr6", "q", "del(6q)"),
        ("chr3", "q", "gain(3q)"),
        ("chr3", "p", "del(3p)"),
        ("chr18", "q", "gain(18q)"),
        ("chr13", "q", "del(13q)"),
        ("chr17", "p", "del(17p)"),
        ("chr1", "q", "gain(1q)"),
        ("chr11", "q", "del(11q)"),
        ("chr12", "p", "gain(12p)"),
        ("chr8", "q", "gain(8q)"),
    ]

    # Also check all arms systematically
    all_arms = []
    for chrom in CHROM_ORDER:
        for arm in ["p", "q"]:
            all_arms.append((chrom, arm))

    print(f"\n  Key LPL/WM-relevant arms:")
    print(f"  {'Event':<14} ", end="")
    for p in PR_PATIENTS:
        print(f"{p.replace('Patient_','P'):<10}", end="")
    print(" | ", end="")
    for p in SD_PATIENTS:
        print(f"{p.replace('Patient_','P'):<10}", end="")
    print(f" | {'PR freq':<10} {'SD freq':<10} {'Diff?'}")
    print(f"  {'-' * 120}")

    arm_data = {}
    for patient in ALL_PATIENTS:
        cns, _, _, _ = load_patient(patient)
        arm_data[patient] = {}
        for chrom, arm in all_arms:
            event, lf, gf, wl = arm_event(cns, chrom, arm)
            arm_data[patient][(chrom, arm)] = (event, lf, gf, wl)

    for chrom, arm, label in arms_to_check:
        print(f"  {label:<14} ", end="")
        pr_count = 0
        sd_count = 0

        for p in PR_PATIENTS:
            ev = arm_data[p][(chrom, arm)][0]
            sym = "YES" if ev in ("gain", "loss") else " - "
            if ev in ("gain", "loss"):
                pr_count += 1
            print(f"{sym:<10}", end="")

        print(" | ", end="")

        for p in SD_PATIENTS:
            ev = arm_data[p][(chrom, arm)][0]
            sym = "YES" if ev in ("gain", "loss") else " - "
            if ev in ("gain", "loss"):
                sd_count += 1
            print(f"{sym:<10}", end="")

        pr_freq = pr_count / len(PR_PATIENTS)
        sd_freq = sd_count / len(SD_PATIENTS)
        diff = "***" if abs(pr_freq - sd_freq) >= 0.4 else ("**" if abs(pr_freq - sd_freq) >= 0.25 else "")
        print(f" | {pr_freq:<10.0%} {sd_freq:<10.0%} {diff}")

    # Systematic scan for differentially altered arms
    print(f"\n  Systematic scan — arms with >25% frequency difference between groups:")
    diff_arms = []
    for chrom, arm in all_arms:
        pr_events = sum(1 for p in PR_PATIENTS if arm_data[p][(chrom, arm)][0] in ("gain", "loss"))
        sd_events = sum(1 for p in SD_PATIENTS if arm_data[p][(chrom, arm)][0] in ("gain", "loss"))
        pr_freq = pr_events / len(PR_PATIENTS)
        sd_freq = sd_events / len(SD_PATIENTS)
        if abs(pr_freq - sd_freq) >= 0.25:
            diff_arms.append((chrom, arm, pr_freq, sd_freq, pr_events, sd_events))

    if diff_arms:
        for chrom, arm, pf, sf, pe, se in sorted(diff_arms, key=lambda x: -abs(x[2]-x[3])):
            direction = "PR-enriched" if pf > sf else "SD-enriched"
            # What type of event
            events_pr = [arm_data[p][(chrom, arm)][0] for p in PR_PATIENTS if arm_data[p][(chrom, arm)][0] != "neutral"]
            events_sd = [arm_data[p][(chrom, arm)][0] for p in SD_PATIENTS if arm_data[p][(chrom, arm)][0] != "neutral"]
            all_events = events_pr + events_sd
            dominant = max(set(all_events), key=all_events.count) if all_events else "?"
            print(f"    {chrom}{arm}: PR={pe}/{len(PR_PATIENTS)} ({pf:.0%}) vs SD={se}/{len(SD_PATIENTS)} ({sf:.0%}) [{direction}] — {dominant}")
    else:
        print("    None found.")

    # ── 3. Gene-level comparison ─────────────────────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("3. GENE-LEVEL CNA COMPARISON")
    print("=" * 90)

    gene_data = {}
    for patient in ALL_PATIENTS:
        _, genes, _, _ = load_patient(patient)
        gene_data[patient] = genes

    print(f"\n  {'Gene':<12} ", end="")
    for p in PR_PATIENTS:
        print(f"{p.replace('Patient_','P'):<10}", end="")
    print(" | ", end="")
    for p in SD_PATIENTS:
        print(f"{p.replace('Patient_','P'):<10}", end="")
    print(f" | {'PR':<6} {'SD':<6} {'Diff?'}")
    print(f"  {'-' * 120}")

    diff_genes = []
    for gene in LPL_GENES:
        pr_altered = 0
        sd_altered = 0
        row_str_pr = []
        row_str_sd = []

        for p in PR_PATIENTS:
            cn, log2, state = gene_cn(gene_data[p], gene)
            if cn != 2:
                pr_altered += 1
                row_str_pr.append(f"CN={cn}")
            else:
                row_str_pr.append("  -  ")

        for p in SD_PATIENTS:
            cn, log2, state = gene_cn(gene_data[p], gene)
            if cn != 2:
                sd_altered += 1
                row_str_sd.append(f"CN={cn}")
            else:
                row_str_sd.append("  -  ")

        pr_freq = pr_altered / len(PR_PATIENTS)
        sd_freq = sd_altered / len(SD_PATIENTS)

        if pr_altered > 0 or sd_altered > 0:
            diff = "***" if abs(pr_freq - sd_freq) >= 0.4 else ("**" if abs(pr_freq - sd_freq) >= 0.25 else "")
            print(f"  {gene:<12} ", end="")
            for s in row_str_pr:
                print(f"{s:<10}", end="")
            print(" | ", end="")
            for s in row_str_sd:
                print(f"{s:<10}", end="")
            direction = "PR" if pr_freq > sd_freq else "SD"
            print(f" | {pr_altered}/{len(PR_PATIENTS):<4} {sd_altered}/{len(SD_PATIENTS):<4} {diff} {direction if diff else ''}")

            if abs(pr_freq - sd_freq) >= 0.25:
                diff_genes.append((gene, pr_freq, sd_freq, pr_altered, sd_altered))

    # ── 4. del(6q) deep dive ────────────────────────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("4. del(6q) DEEP DIVE BY RESPONSE GROUP")
    print("=" * 90)

    for patient in PR_PATIENTS + SD_PATIENTS:
        cns, genes, _, _ = load_patient(patient)
        group = "PR" if patient in PR_PATIENTS else "SD"
        chr6q = cns[(cns["chromosome"] == "chr6") & (cns["start"] > 58e6)]
        loss_mb = chr6q[chr6q["cn"] < 2]["length"].sum() / 1e6
        total_6q = chr6q["length"].sum() / 1e6

        # Key 6q genes
        tnfaip3_cn, _, _ = gene_cn(genes, "TNFAIP3")
        bclaf1_cn, _, _ = gene_cn(genes, "BCLAF1")
        ibtk_cn, _, _ = gene_cn(genes, "IBTK")
        ros1_cn, _, _ = gene_cn(genes, "ROS1")

        print(f"  {patient:<12} [{group}]: 6q loss={loss_mb:.1f}Mb/{total_6q:.0f}Mb "
              f"| TNFAIP3=CN{tnfaip3_cn} BCLAF1=CN{bclaf1_cn} IBTK=CN{ibtk_cn} ROS1=CN{ros1_cn}")

    # ── 5. TMB and mutation burden ───────────────────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("5. SOMATIC MUTATION BURDEN")
    print("=" * 90)

    print(f"\n  {'Patient':<12} {'Group':<6} {'PASS variants':<16} {'TMB (mut/Mb)':<14} {'Category'}")
    print(f"  {'-' * 60}")
    for p in PR_PATIENTS + SD_PATIENTS:
        m = metrics[p]
        cat = "High" if m["tmb"] >= 20 else ("Intermediate" if m["tmb"] >= 10 else "Low")
        variants = int(m["tmb"] * 33)
        print(f"  {p:<12} {m['group']:<6} {variants:<16} {m['tmb']:<14.2f} {cat}")

    print(f"\n  PR mean TMB: {pr_tmb:.2f} mut/Mb")
    print(f"  SD mean TMB: {sd_tmb:.2f} mut/Mb")

    # ── 6. Summary of differentiating features ──────────────────────────────
    print(f"\n\n{'=' * 90}")
    print("6. SUMMARY OF POTENTIALLY DIFFERENTIATING FEATURES")
    print("=" * 90)

    print("""
  A. DIRECTLY SUPPORTED BY DATA:
  ─────────────────────────────""")

    # del6q
    pr_del6q = sum(1 for p in PR_PATIENTS if arm_data[p][("chr6","q")][0] == "loss")
    sd_del6q = sum(1 for p in SD_PATIENTS if arm_data[p][("chr6","q")][0] == "loss")
    print(f"    - del(6q): PR={pr_del6q}/{len(PR_PATIENTS)} ({pr_del6q/len(PR_PATIENTS):.0%}) vs "
          f"SD={sd_del6q}/{len(SD_PATIENTS)} ({sd_del6q/len(SD_PATIENTS):.0%})")

    # Genome fraction altered
    print(f"    - Genome fraction altered: PR={pr_frac:.1%} vs SD={sd_frac:.1%}")

    # TMB
    print(f"    - TMB: PR={pr_tmb:.1f} vs SD={sd_tmb:.1f} mut/Mb")

    # Cancer gene burden
    print(f"    - Cancer gene CN burden: PR={pr_cancer:.1f} vs SD={sd_cancer:.1f} genes")

    # Differential genes
    if diff_genes:
        print(f"\n    Gene-level differences (>25% frequency gap):")
        for gene, pf, sf, pa, sa in sorted(diff_genes, key=lambda x: -abs(x[1]-x[2])):
            direction = "PR-enriched" if pf > sf else "SD-enriched"
            print(f"      {gene}: PR={pa}/{len(PR_PATIENTS)} vs SD={sa}/{len(SD_PATIENTS)} [{direction}]")

    # Differential arms
    if diff_arms:
        print(f"\n    Arm-level differences (>25% frequency gap):")
        for chrom, arm, pf, sf, pe, se in sorted(diff_arms, key=lambda x: -abs(x[2]-x[3]))[:10]:
            direction = "PR-enriched" if pf > sf else "SD-enriched"
            print(f"      {chrom}{arm}: PR={pe}/{len(PR_PATIENTS)} vs SD={se}/{len(SD_PATIENTS)} [{direction}]")

    print("""
  B. LITERATURE-SUPPORTED INTERPRETATIONS:
  ────────────────────────────────────────
    - del(6q) is the hallmark CNV of LPL/WM, associated with adverse prognosis
      (Ocio 2007; Garcia-Sanz 2021). If enriched in one group, it may reflect
      more aggressive disease biology that could paradoxically respond better
      to immunotherapy (higher neoantigen load from genomic instability).
    - Higher TMB has been associated with better immunotherapy response in
      many solid tumors; if this extends to DNA vaccine immunotherapy in LPL/WM,
      it could explain differential vaccine efficacy.
    - Genes in the NF-kB pathway (TNFAIP3, MAP3K14) could modulate immune
      microenvironment and vaccine response.

  C. SPECULATIVE / WEAKLY SUPPORTED:
  ──────────────────────────────────
    - With only 8 patients (3 PR vs 5 SD), no statistical significance can
      be established. All observations are hypothesis-generating only.
    - Differences in sex distribution (if any) could confound the analysis.
    - Vaccine response may depend more on mutation-level features (MYD88 L265P,
      CXCR4 WHIM, neoantigen quality) than on CNV profiles alone.
    - Tumor purity differences between groups could artifactually affect
      CNV detection sensitivity.
""")


if __name__ == "__main__":
    main()
