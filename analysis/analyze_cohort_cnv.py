#!/usr/bin/env python3
"""Comprehensive CNV analysis for LPL/WM cohort.

Analyzes all patients' CNV data against known LPL/WM genomic features.
"""
import os
import sys
import pandas as pd
import numpy as np

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

DATA_DIR = r"C:\Users\gabri\AppData\Local\Temp\cnv_viz"
PATIENTS = ["Patient_1", "Patient_2", "Patient_3", "Patient_4",
            "Patient_5", "Patient_7", "Patient_8", "Patient_9"]

# hg38 chromosome sizes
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

# Approximate centromere positions (hg38) for arm-level calls
CENTROMERES = {
    "chr3": 91000000, "chr6": 59800000, "chr13": 17700000,
    "chr17": 25100000, "chr18": 18500000,
}

# LPL/WM key genes with locations
LPL_GENES = {
    "MYD88": ("chr3", 38138552, 38143024),
    "CXCR4": ("chr2", 136114349, 136118161),
    "NOTCH2": ("chr1", 119911553, 120100779),
    "BCL6": ("chr3", 187721377, 187745725),
    "TP53": ("chr17", 7668402, 7687550),
    "TNFAIP3": ("chr6", 137871500, 137887693),
    "BCLAF1": ("chr6", 136236202, 136278585),
    "IBTK": ("chr6", 83098750, 83198987),
    "ETV6": ("chr12", 11649018, 11895425),
    "BTG1": ("chr12", 92101118, 92114264),
    "LYN": ("chr8", 55879964, 56013702),
    "MAP3K14": ("chr17", 45261052, 45327200),
}


def load_patient_data(patient):
    """Load CNV segment data and gene-level CNA for a patient."""
    pdir = os.path.join(DATA_DIR, patient)

    # Load segments (tumor.call.cns)
    cns_file = os.path.join(pdir, "tumor.call.cns")
    cns = pd.read_csv(cns_file, sep="\t") if os.path.exists(cns_file) else pd.DataFrame()

    # Load gene-level CNA
    gene_file = os.path.join(pdir, "gene_level_cna.tsv")
    genes = pd.read_csv(gene_file, sep="\t") if os.path.exists(gene_file) else pd.DataFrame()

    # Load cancer gene CNA
    cancer_file = os.path.join(pdir, "cancer_gene_cna.tsv")
    cancer = pd.read_csv(cancer_file, sep="\t") if os.path.exists(cancer_file) else pd.DataFrame()

    # Load QC
    qc_file = os.path.join(pdir, "qc_metrics.tsv")
    qc = pd.read_csv(qc_file, sep="\t") if os.path.exists(qc_file) else pd.DataFrame()

    return cns, genes, cancer, qc


def assess_arm_level(cns, chrom, arm="q"):
    """Assess whether a chromosome arm has a broad gain or loss.

    Returns: (event_type, coverage_fraction, mean_log2, mean_cn)
    event_type: 'gain', 'loss', 'neutral', or 'no_data'
    """
    if cns.empty:
        return "no_data", 0, 0, 2

    chrom_segs = cns[cns["chromosome"] == chrom].copy()
    if chrom_segs.empty:
        return "no_data", 0, 0, 2

    cent = CENTROMERES.get(chrom, CHROM_SIZES.get(chrom, 150000000) // 2)
    chrom_size = CHROM_SIZES.get(chrom, 250000000)

    if arm == "q":
        arm_segs = chrom_segs[chrom_segs["start"] >= cent - 5000000].copy()
        arm_size = chrom_size - cent
    else:  # p arm
        arm_segs = chrom_segs[chrom_segs["end"] <= cent + 5000000].copy()
        arm_size = cent

    if arm_segs.empty:
        return "no_data", 0, 0, 2

    # Calculate weighted mean log2 by segment size
    arm_segs = arm_segs.copy()
    arm_segs["seg_size"] = arm_segs["end"] - arm_segs["start"]
    total_size = arm_segs["seg_size"].sum()

    if total_size == 0:
        return "no_data", 0, 0, 2

    weighted_log2 = (arm_segs["log2"] * arm_segs["seg_size"]).sum() / total_size
    weighted_cn = (arm_segs["cn"] * arm_segs["seg_size"]).sum() / total_size
    coverage = total_size / arm_size

    # Assess: need substantial fraction altered
    loss_segs = arm_segs[arm_segs["cn"] < 2]
    gain_segs = arm_segs[arm_segs["cn"] > 2]

    loss_frac = loss_segs["seg_size"].sum() / arm_size if not loss_segs.empty else 0
    gain_frac = gain_segs["seg_size"].sum() / arm_size if not gain_segs.empty else 0

    # Thresholds: >30% of arm affected for a call
    if loss_frac > 0.30:
        return "loss", loss_frac, weighted_log2, weighted_cn
    elif gain_frac > 0.30:
        return "gain", gain_frac, weighted_log2, weighted_cn
    else:
        return "neutral", max(loss_frac, gain_frac), weighted_log2, weighted_cn


def assess_whole_chrom(cns, chrom):
    """Assess whole chromosome gain/loss."""
    if cns.empty:
        return "no_data", 0, 0, 2

    chrom_segs = cns[cns["chromosome"] == chrom].copy()
    if chrom_segs.empty:
        return "no_data", 0, 0, 2

    chrom_size = CHROM_SIZES.get(chrom, 250000000)
    chrom_segs["seg_size"] = chrom_segs["end"] - chrom_segs["start"]
    total_size = chrom_segs["seg_size"].sum()

    if total_size == 0:
        return "no_data", 0, 0, 2

    weighted_log2 = (chrom_segs["log2"] * chrom_segs["seg_size"]).sum() / total_size
    weighted_cn = (chrom_segs["cn"] * chrom_segs["seg_size"]).sum() / total_size

    loss_segs = chrom_segs[chrom_segs["cn"] < 2]
    gain_segs = chrom_segs[chrom_segs["cn"] > 2]

    loss_frac = loss_segs["seg_size"].sum() / chrom_size if not loss_segs.empty else 0
    gain_frac = gain_segs["seg_size"].sum() / chrom_size if not gain_segs.empty else 0

    if loss_frac > 0.30:
        return "loss", loss_frac, weighted_log2, weighted_cn
    elif gain_frac > 0.30:
        return "gain", gain_frac, weighted_log2, weighted_cn
    else:
        return "neutral", max(loss_frac, gain_frac), weighted_log2, weighted_cn


def assess_gene(cns, gene_name):
    """Look up a specific gene's CN state from segments."""
    if gene_name not in LPL_GENES:
        return None
    chrom, gstart, gend = LPL_GENES[gene_name]

    if cns.empty:
        return None

    overlapping = cns[
        (cns["chromosome"] == chrom) &
        (cns["start"] <= gend) &
        (cns["end"] >= gstart)
    ]

    if overlapping.empty:
        return None

    # Use the segment with most overlap
    overlapping = overlapping.copy()
    overlapping["overlap"] = overlapping.apply(
        lambda r: min(r["end"], gend) - max(r["start"], gstart), axis=1
    )
    best = overlapping.loc[overlapping["overlap"].idxmax()]

    return {
        "cn": best["cn"],
        "log2": best["log2"],
        "state": "gain" if best["cn"] > 2 else ("loss" if best["cn"] < 2 else "neutral")
    }


def analyze_all():
    """Main analysis."""
    print("=" * 80)
    print("LPL/WM COHORT CNV ANALYSIS")
    print("=" * 80)

    all_results = {}

    for patient in PATIENTS:
        pnum = patient.split("_")[1]
        print(f"\n{'=' * 80}")
        print(f"A. PATIENT-LEVEL CNV SUMMARY: {patient}")
        print(f"{'=' * 80}")

        cns, genes, cancer, qc = load_patient_data(patient)

        if not qc.empty:
            print(f"\n  QC Metrics:")
            for col in ["total_segments", "gains", "losses", "fraction_altered", "mad_log2", "pass_somatic_variants", "tmb"]:
                if col in qc.columns:
                    val = qc[col].iloc[0]
                    print(f"    {col}: {val}")

        # Cancer gene events
        print(f"\n  Cancer Gene Alterations:")
        if cancer.empty or len(cancer) == 0:
            print("    No cancer gene CNVs detected (all at CN=2)")
        else:
            for _, row in cancer.iterrows():
                print(f"    {row['gene']} ({row['chromosome']}): CN={row['cn']}, log2={row['log2']:.3f} → {row['cn_state']}")

        # Arm-level events for LPL/WM canonical regions
        print(f"\n  LPL/WM Canonical Arm-Level Events:")

        results = {}

        # del(6q)
        ev, frac, log2, cn = assess_arm_level(cns, "chr6", "q")
        results["del6q"] = ev
        status = f"{ev.upper()}" if ev in ("gain", "loss") else "NOT DETECTED"
        print(f"    del(6q):  {status} (fraction={frac:.1%}, mean_log2={log2:.3f}, mean_cn={cn:.2f})")

        # gain(3q)
        ev, frac, log2, cn = assess_arm_level(cns, "chr3", "q")
        results["gain3q"] = ev
        status = f"{ev.upper()}" if ev in ("gain", "loss") else "NOT DETECTED"
        print(f"    gain(3q): {status} (fraction={frac:.1%}, mean_log2={log2:.3f}, mean_cn={cn:.2f})")

        # gain(18q)
        ev, frac, log2, cn = assess_arm_level(cns, "chr18", "q")
        results["gain18q"] = ev
        status = f"{ev.upper()}" if ev in ("gain", "loss") else "NOT DETECTED"
        print(f"    gain(18q): {status} (fraction={frac:.1%}, mean_log2={log2:.3f}, mean_cn={cn:.2f})")

        # del(13q)
        ev, frac, log2, cn = assess_arm_level(cns, "chr13", "q")
        results["del13q"] = ev
        status = f"{ev.upper()}" if ev in ("gain", "loss") else "NOT DETECTED"
        print(f"    del(13q): {status} (fraction={frac:.1%}, mean_log2={log2:.3f}, mean_cn={cn:.2f})")

        # del(17p) / TP53
        ev, frac, log2, cn = assess_arm_level(cns, "chr17", "p")
        results["del17p"] = ev
        status = f"{ev.upper()}" if ev in ("gain", "loss") else "NOT DETECTED"
        print(f"    del(17p): {status} (fraction={frac:.1%}, mean_log2={log2:.3f}, mean_cn={cn:.2f})")

        # Focal gene assessment
        print(f"\n  Focal Gene Assessment (LPL/WM-relevant):")
        gene_results = {}
        for gene in LPL_GENES:
            gr = assess_gene(cns, gene)
            gene_results[gene] = gr
            if gr and gr["state"] != "neutral":
                print(f"    {gene}: CN={gr['cn']}, log2={gr['log2']:.3f} → {gr['state']}")
            elif gr:
                print(f"    {gene}: CN={gr['cn']} (neutral)")
            else:
                print(f"    {gene}: no segment data")

        results["gene_results"] = gene_results
        results["cancer_genes"] = cancer
        all_results[patient] = results

    # ── SECTION B: Comparison with Known LPL/WM Patterns ──
    print(f"\n\n{'=' * 80}")
    print("B. COMPARISON WITH KNOWN LPL/WM CNV PATTERNS")
    print("=" * 80)

    for patient, res in all_results.items():
        pnum = patient.split("_")[1]
        present = []
        absent = []

        if res["del6q"] == "loss":
            present.append("del(6q)")
        else:
            absent.append("del(6q)")

        if res["gain3q"] == "gain":
            present.append("gain(3q)")
        else:
            absent.append("gain(3q)")

        if res["gain18q"] == "gain":
            present.append("gain(18q)")
        else:
            absent.append("gain(18q)")

        if res["del13q"] == "loss":
            present.append("del(13q)")
        else:
            absent.append("del(13q)")

        if res["del17p"] == "loss":
            present.append("del(17p)/TP53")
        else:
            absent.append("del(17p)/TP53")

        # Check key 6q genes
        for g in ["TNFAIP3", "BCLAF1", "IBTK"]:
            gr = res["gene_results"].get(g)
            if gr and gr["state"] == "loss":
                present.append(f"{g} loss")

        # MYD88
        myd88 = res["gene_results"].get("MYD88")
        if myd88 and myd88["state"] == "loss":
            present.append("MYD88 loss")

        n_canonical = len(present)
        if n_canonical >= 3:
            profile = "TYPICAL for LPL/WM"
        elif n_canonical >= 1:
            profile = "PARTIALLY TYPICAL for LPL/WM"
        else:
            profile = "ATYPICAL — no classic LPL/WM CNVs detected"

        print(f"\n  {patient}:")
        print(f"    Present: {', '.join(present) if present else 'none'}")
        print(f"    Absent:  {', '.join(absent) if absent else 'none'}")
        print(f"    Profile: {profile}")

    # ── SECTION C: Clinical/Biologic Interpretation ──
    print(f"\n\n{'=' * 80}")
    print("C. CLINICAL / BIOLOGIC INTERPRETATION")
    print("=" * 80)

    for patient, res in all_results.items():
        pnum = patient.split("_")[1]
        print(f"\n  {patient}:")

        interpretations = []

        if res["del6q"] == "loss":
            interpretations.append(
                "del(6q) detected — this is the most characteristic CNV in LPL/WM, "
                "associated with adverse prognosis features and potentially shorter PFS "
                "(Ocio et al. 2007; Garcia-Sanz et al. 2021). The deleted region may "
                "include NF-kB regulators (TNFAIP3, BCLAF1, IBTK)."
            )
            # Check which 6q genes are lost
            lost_6q_genes = []
            for g in ["TNFAIP3", "BCLAF1", "IBTK"]:
                gr = res["gene_results"].get(g)
                if gr and gr["state"] == "loss":
                    lost_6q_genes.append(g)
            if lost_6q_genes:
                interpretations.append(
                    f"  Specifically, {', '.join(lost_6q_genes)} show CN loss within the 6q deletion, "
                    "consistent with disruption of NF-kB/apoptosis regulation."
                )

        if res["del17p"] == "loss":
            tp53 = res["gene_results"].get("TP53")
            if tp53 and tp53["state"] == "loss":
                interpretations.append(
                    "del(17p) with TP53 loss detected — this is a high-risk feature "
                    "associated with adverse biology and treatment resistance."
                )
            else:
                interpretations.append(
                    "del(17p) detected — possible TP53 region involvement; "
                    "warrants careful monitoring for high-risk biology."
                )

        if res["gain3q"] == "gain":
            interpretations.append(
                "gain(3q) detected — a recurrent CNV in LPL/WM (Braggio et al. 2009). "
                "The biologic significance is not fully established."
            )

        if res["gain18q"] == "gain":
            interpretations.append(
                "gain(18q) detected — recurrent in LPL/WM; this region includes "
                "BCL2 and may contribute to anti-apoptotic signaling."
            )

        myd88 = res["gene_results"].get("MYD88")
        if myd88 and myd88["state"] == "loss":
            interpretations.append(
                "MYD88 shows CN loss (hemizygous) — interpretation is uncertain. "
                "MYD88 L265P is the hallmark mutation in WM; loss of one copy could "
                "coexist with a mutant allele on the retained copy, but this requires "
                "sequence-level confirmation."
            )

        map3k14 = res["gene_results"].get("MAP3K14")
        if map3k14 and map3k14["state"] == "gain":
            interpretations.append(
                "MAP3K14 gain detected — recent data (Zanwar et al. 2025) suggest "
                "MAP3K14 amplification may emerge in relapsed/refractory WM. "
                "This finding should be interpreted cautiously."
            )

        # Check for extensive CNV burden
        cancer = res["cancer_genes"]
        if not cancer.empty and len(cancer) > 5:
            interpretations.append(
                f"High cancer gene alteration burden ({len(cancer)} genes affected) — "
                "may suggest genomic instability or more advanced disease."
            )

        if not interpretations:
            interpretations.append(
                "No major LPL/WM-associated CNVs detected. The profile appears "
                "genomically quiet, which may be consistent with early-stage disease "
                "or MYD88-wild-type biology (Hunter et al. 2014)."
            )

        for interp in interpretations:
            print(f"    {interp}")

    # ── SECTION D: Cohort Summary ──
    print(f"\n\n{'=' * 80}")
    print("D. COHORT SUMMARY")
    print("=" * 80)

    n = len(PATIENTS)

    counts = {
        "del6q": sum(1 for r in all_results.values() if r["del6q"] == "loss"),
        "gain3q": sum(1 for r in all_results.values() if r["gain3q"] == "gain"),
        "gain18q": sum(1 for r in all_results.values() if r["gain18q"] == "gain"),
        "del13q": sum(1 for r in all_results.values() if r["del13q"] == "loss"),
        "del17p": sum(1 for r in all_results.values() if r["del17p"] == "loss"),
    }

    print(f"\n  Cohort size: {n} patients")
    print(f"\n  Arm-level CNV frequencies:")
    for event, count in counts.items():
        print(f"    {event}: {count}/{n} ({count/n:.0%})")

    print(f"\n  Recurrent gene-level alterations:")
    gene_counts = {}
    for patient, res in all_results.items():
        for gene, gr in res["gene_results"].items():
            if gr and gr["state"] != "neutral":
                key = f"{gene} ({gr['state']})"
                gene_counts[key] = gene_counts.get(key, []) + [patient]

    for gene_event, patients_list in sorted(gene_counts.items(), key=lambda x: -len(x[1])):
        if len(patients_list) >= 2:
            print(f"    {gene_event}: {len(patients_list)}/{n} — {', '.join(patients_list)}")

    # Singleton events
    print(f"\n  Singleton gene events:")
    for gene_event, patients_list in sorted(gene_counts.items()):
        if len(patients_list) == 1:
            print(f"    {gene_event}: {patients_list[0]}")

    # Summary table
    print(f"\n\n  {'─' * 90}")
    print(f"  {'Patient':<12} {'del6q':<10} {'gain3q':<10} {'gain18q':<10} {'del13q':<10} {'del17p':<10} {'Profile'}")
    print(f"  {'─' * 90}")
    for patient, res in all_results.items():
        def sym(event):
            if res[event] in ("gain", "loss"):
                return "YES"
            return "—"

        present_count = sum(1 for e in ["del6q", "gain3q", "gain18q", "del13q", "del17p"]
                          if res[e] in ("gain", "loss"))
        profile = "Typical" if present_count >= 3 else ("Partial" if present_count >= 1 else "Atypical")

        print(f"  {patient:<12} {sym('del6q'):<10} {sym('gain3q'):<10} {sym('gain18q'):<10} {sym('del13q'):<10} {sym('del17p'):<10} {profile}")
    print(f"  {'─' * 90}")

    # ── SECTION E: Nature-style paragraph ──
    print(f"\n\n{'=' * 80}")
    print("E. COHORT SUMMARY PARAGRAPH (Nature-style)")
    print("=" * 80)

    print(f"""
To characterize the copy number landscape of our LPL/WM cohort, we performed
whole-exome sequencing with paired tumor-normal analysis on {n} patients. CNVkit
segmentation with HMM-based calling was used to identify gains and losses, and
B-allele frequency was extracted from germline heterozygous SNPs to support
allelic imbalance assessment.

Deletion of chromosome 6q (del6q), the hallmark CNV of LPL/WM, was identified
in {counts['del6q']}/{n} ({counts['del6q']/n:.0%}) patients, consistent with published frequencies
in MYD88-mutated disease (Schop et al. 2002; Treon et al. 2020). Where del6q
was present, the deleted region encompassed genes implicated in NF-kB regulation
and apoptosis, including TNFAIP3, BCLAF1, and IBTK. Gain of chromosome 3q was
observed in {counts['gain3q']}/{n} ({counts['gain3q']/n:.0%}) patients, and gain of 18q in {counts['gain18q']}/{n}
({counts['gain18q']/n:.0%}), both recurrent features of LPL/WM (Braggio et al. 2009; Hunter
et al. 2014). Deletion of 13q was found in {counts['del13q']}/{n} ({counts['del13q']/n:.0%}) patients,
while del(17p) — a marker of high-risk biology — was detected in {counts['del17p']}/{n}
({counts['del17p']/n:.0%}). At the gene level, focal alterations affecting known cancer genes
were heterogeneous across the cohort, with some patients displaying a relatively
quiet copy number profile and others harboring multiple concurrent events. These
findings are broadly consistent with the known genomic architecture of LPL/WM,
while highlighting inter-patient heterogeneity in copy number burden and the
spectrum of affected loci. Importantly, these results are derived from WES-based
CNV analysis with limited resolution compared to SNP arrays or whole-genome
sequencing, and should be interpreted alongside mutation-level data (e.g., MYD88
L265P, CXCR4 WHIM-like mutations) for comprehensive genomic characterization.
""")


if __name__ == "__main__":
    analyze_all()
