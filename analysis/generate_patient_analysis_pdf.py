#!/usr/bin/env python3
"""Generate CNV Analysis PDF for any LPL/WM patient.

Usage:
    python generate_patient_analysis_pdf.py Patient_2
    python generate_patient_analysis_pdf.py Patient_2 Patient_3 Patient_4
"""

import sys
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

DATA_DIR = r"C:\Users\gabri\AppData\Local\Temp\cnv_viz"

CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_SIZES = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
    "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
    "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
    "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
    "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
}

# Patients 1-5 are male, 7-9 are female
# Note: Patient_9 shows anomalous chrY signal (238 bins, log2=+0.54) despite
# being female — flagged as potential sample QC issue
MALE_PATIENTS = {"Patient_1", "Patient_2", "Patient_3", "Patient_4", "Patient_5"}

CANCER_GENES = [
    "TP53", "KRAS", "NRAS", "BRAF", "PIK3CA", "PTEN", "APC", "SMAD4",
    "EGFR", "ERBB2", "MYC", "CCND1", "CDK4", "CDK6", "RB1", "CDKN2A",
    "BRCA1", "BRCA2", "ATM", "PALB2", "MLH1", "MSH2", "MSH6", "PMS2",
    "FGFR1", "FGFR2", "FGFR3", "MET", "ALK", "ROS1", "RET",
    "NOTCH1", "NOTCH2", "JAK2", "STAT3", "BCL2", "BCL6", "MYD88",
    "ARID1A", "KMT2D", "CREBBP", "EP300", "EZH2", "NF1", "NF2",
    "VHL", "FBXW7", "CXCR4", "MAP3K14", "IBTK", "TNFAIP3", "BCLAF1",
    "ETV6", "BTG1", "LYN",
]

LPL_KEY_GENES = ["MYD88", "CXCR4", "NOTCH2", "BCL6", "TP53", "IBTK",
                  "TNFAIP3", "BCLAF1", "ETV6", "BTG1", "LYN", "MAP3K14"]


def _wrap(text, max_chars=95):
    words = text.split()
    lines, cur = [], ""
    for w in words:
        if len(cur) + len(w) + 1 > max_chars:
            lines.append(cur); cur = w
        else:
            cur = f"{cur} {w}" if cur else w
    if cur: lines.append(cur)
    return lines


def text_page(pdf, title, sections, page_num=None):
    fig, ax = plt.subplots(figsize=(8.5, 11))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    y = 0.95
    ax.text(0.5, y, title, ha="center", va="top", fontsize=16,
            fontweight="bold", family="serif")
    y -= 0.04
    ax.axhline(y=y, xmin=0.05, xmax=0.95, color="black", linewidth=1.2)
    y -= 0.025

    for s in sections:
        if s["type"] == "heading":
            y -= 0.012
            ax.text(0.05, y, s["text"], ha="left", va="top", fontsize=12,
                    fontweight="bold", family="serif", color="#1a1a6c")
            y -= 0.022
            ax.axhline(y=y, xmin=0.05, xmax=0.95, color="#ccc", linewidth=0.5)
            y -= 0.01
        elif s["type"] == "paragraph":
            for line in _wrap(s["text"]):
                ax.text(0.06, y, line, ha="left", va="top", fontsize=9,
                        family="serif"); y -= 0.018
        elif s["type"] == "bullet":
            for i, line in enumerate(_wrap(s["text"], 90)):
                if i == 0:
                    ax.text(0.07, y, "\u2022", ha="left", va="top",
                            fontsize=9, family="serif")
                ax.text(0.09, y, line, ha="left", va="top", fontsize=9,
                        family="serif"); y -= 0.018
        elif s["type"] == "table":
            col_x = s.get("col_x", [0.06, 0.25, 0.40, 0.55, 0.72])
            y -= 0.005
            for j, h in enumerate(s["headers"]):
                ax.text(col_x[j], y, h, ha="left", va="top", fontsize=8.5,
                        fontweight="bold", family="monospace", color="#1a1a6c")
            y -= 0.018
            ax.axhline(y=y, xmin=0.05, xmax=0.95, color="#888", linewidth=0.5)
            y -= 0.005
            for row in s["rows"]:
                for j, cell in enumerate(row):
                    c, fw = "black", "normal"
                    cs = str(cell)
                    if "***" in cs: c, fw, cs = "#CC0000", "bold", cs.replace("***","")
                    elif "gain" in cs.lower(): c = "#CC0000"
                    elif "loss" in cs.lower() or "del" in cs.lower(): c = "#2255CC"
                    ax.text(col_x[j], y, cs, ha="left", va="top", fontsize=8,
                            family="monospace", color=c, fontweight=fw)
                y -= 0.017
        elif s["type"] == "spacer":
            y -= s.get("height", 0.015)

    if page_num:
        ax.text(0.95, 0.02, f"Page {page_num}", ha="right", va="bottom",
                fontsize=8, color="#888", family="serif")
    pdf.savefig(fig, bbox_inches="tight"); plt.close(fig)


def analyze_patient(patient_name, data_dir):
    """Analyze a single patient and return findings dict."""
    pdir = os.path.join(data_dir, patient_name)
    num = patient_name.replace("Patient_", "")

    is_male = patient_name in MALE_PATIENTS
    chroms = CHROM_ORDER if is_male else [c for c in CHROM_ORDER if c != "chrY"]

    call_cns = pd.read_csv(os.path.join(pdir, "tumor.call.cns"), sep="\t")
    call_cns = call_cns[call_cns["chromosome"].isin(chroms)].copy()
    call_cns["length"] = call_cns["end"] - call_cns["start"]
    total_bp = call_cns["length"].sum()

    genes = pd.read_csv(os.path.join(pdir, "gene_level_cna.tsv"), sep="\t")

    baf_file = os.path.join(pdir, "baf_data.tsv")
    n_baf = 0
    if os.path.exists(baf_file):
        baf_df = pd.read_csv(baf_file, sep="\t")
        n_baf = len(baf_df)

    # QC
    cnr = pd.read_csv(os.path.join(pdir, "tumor.cnr"), sep="\t")
    cnr = cnr[cnr["chromosome"].isin(chroms)]

    findings = {
        "patient": patient_name,
        "num": num,
        "is_male": is_male,
        "chroms": chroms,
        "total_segments": len(call_cns),
        "median_log2": round(cnr["log2"].median(), 4),
        "mad_log2": round((cnr["log2"] - cnr["log2"].median()).abs().median() * 1.4826, 4),
        "mean_depth": round(cnr["depth"].mean(), 1),
        "n_baf": n_baf,
    }

    # CN fractions
    frac_altered = call_cns[call_cns["cn"] != 2]["length"].sum() / total_bp
    findings["frac_altered"] = round(frac_altered, 4)

    cn_dist = {}
    for cn_val in sorted(call_cns["cn"].unique()):
        n_seg = int((call_cns["cn"] == cn_val).sum())
        frac = call_cns[call_cns["cn"] == cn_val]["length"].sum() / total_bp
        cn_dist[cn_val] = {"n_seg": n_seg, "frac": round(frac, 4)}
    findings["cn_dist"] = cn_dist

    # Somatic variants / TMB
    pass_count = 0
    import gzip
    vcf = os.path.join(pdir, "somatic.filtered.vcf.gz")
    if os.path.exists(vcf):
        with gzip.open(vcf, "rt") as f:
            for line in f:
                if not line.startswith("#"):
                    fields = line.split("\t")
                    if len(fields) >= 7 and fields[6] == "PASS":
                        pass_count += 1
    findings["pass_variants"] = pass_count
    findings["tmb"] = round(pass_count / 33.0, 2)

    # Chromosome-level alterations
    chrom_alt = {}
    for chrom in chroms:
        c = call_cns[call_cns["chromosome"] == chrom]
        gain = c[c["cn"] > 2]["length"].sum()
        loss = c[c["cn"] < 2]["length"].sum()
        sz = CHROM_SIZES.get(chrom, 1)
        chrom_alt[chrom] = {"gain_mb": round(gain/1e6, 1),
                            "loss_mb": round(loss/1e6, 1),
                            "gain_pct": round(100*gain/sz, 1),
                            "loss_pct": round(100*loss/sz, 1)}
    findings["chrom_alt"] = chrom_alt

    # 6q analysis
    chr6q = call_cns[(call_cns["chromosome"] == "chr6") & (call_cns["start"] > 58e6)]
    findings["del6q_loss_mb"] = round(
        chr6q[chr6q["cn"] < 2]["length"].sum() / 1e6, 1)
    findings["del6q_present"] = findings["del6q_loss_mb"] > 5  # >5Mb = significant

    # Key gene CNA
    gene_status = {}
    for g in LPL_KEY_GENES:
        hit = genes[genes["gene"] == g]
        if len(hit) > 0:
            r = hit.iloc[0]
            gene_status[g] = {"cn": int(r["cn"]), "log2": round(r["log2"], 3),
                              "state": r["cn_state"]}
        else:
            gene_status[g] = {"cn": "N/A", "log2": "N/A", "state": "not found"}
    findings["gene_status"] = gene_status

    # Altered cancer genes
    altered_cancer = genes[(genes["gene"].isin(CANCER_GENES)) & (genes["cn"] != 2)]
    findings["altered_cancer_genes"] = [
        {"gene": r["gene"], "cn": int(r["cn"]), "log2": round(r["log2"], 3),
         "state": r["cn_state"]} for _, r in altered_cancer.iterrows()
    ]
    findings["n_altered_genes"] = int((genes["cn"] != 2).sum())

    # Unique features
    unique = []
    gs = gene_status
    if gs.get("MYD88", {}).get("cn", 2) != 2:
        unique.append(f"MYD88 CN={gs['MYD88']['cn']} ({gs['MYD88']['state']})")
    if gs.get("CXCR4", {}).get("cn", 2) != 2:
        unique.append(f"CXCR4 CN={gs['CXCR4']['cn']} ({gs['CXCR4']['state']})")
    if chrom_alt.get("chrX", {}).get("loss_pct", 0) > 50:
        unique.append(f"Massive chrX loss ({chrom_alt['chrX']['loss_pct']}%)")
    if is_male and "chrY" in chrom_alt:
        y_alt = chrom_alt["chrY"]
        if y_alt["loss_pct"] > 30:
            unique.append(f"chrY loss ({y_alt['loss_pct']}%) — loss of Y is recurrent in hematologic malignancies")
        elif y_alt["gain_pct"] > 30:
            unique.append(f"chrY gain ({y_alt['gain_pct']}%)")
    if findings["tmb"] >= 10:
        cat = "TMB-High" if findings["tmb"] >= 20 else "TMB-Intermediate"
        unique.append(f"{cat} ({findings['tmb']} mut/Mb)")
    if not findings["del6q_present"]:
        unique.append("Absence of large del(6q)")
    if findings["del6q_present"]:
        unique.append(f"del(6q) present ({findings['del6q_loss_mb']} Mb)")
    for g_info in findings["altered_cancer_genes"]:
        if g_info["gene"] not in ["MYD88", "CXCR4"] and g_info["gene"] in LPL_KEY_GENES:
            unique.append(f"{g_info['gene']} {g_info['state']} (CN={g_info['cn']})")
    findings["unique"] = unique

    # Purity estimate
    if n_baf > 50:
        baf_df = baf_df[baf_df["chromosome"].isin(chroms)]
        mirror = baf_df["tumor_baf"].apply(lambda x: min(x, 1-x))
        # Assign to CN segments
        cn_vals = []
        for _, row in baf_df.iterrows():
            seg = call_cns[(call_cns["chromosome"]==row["chromosome"]) &
                           (call_cns["start"]<=row["position"]) &
                           (call_cns["end"]>row["position"])]
            cn_vals.append(seg.iloc[0]["cn"] if len(seg)>0 else 2)
        baf_df["cn"] = cn_vals
        loh = baf_df[baf_df["cn"]==1]["tumor_baf"].apply(lambda x: min(x,1-x))
        if len(loh) > 20:
            findings["purity"] = round(max(0.05, min(1.0, 1 - 2*loh.median())), 3)
        else:
            findings["purity"] = "N/A"
    else:
        findings["purity"] = "N/A"

    weighted_cn = (call_cns["cn"] * call_cns["length"]).sum() / total_bp
    findings["ploidy"] = round(weighted_cn, 2)

    return findings


def generate_pdf(findings, out_path):
    """Generate the 4-page analysis PDF for one patient."""
    p = findings
    num = p["num"]
    name = p["patient"]
    gs = p["gene_status"]

    with PdfPages(out_path) as pdf:
        # PAGE 1
        text_page(pdf, f"Patient {num} — CNV Analysis in the Context of LPL/WM", [
            {"type": "heading", "text": "1. Clinical Context"},
            {"type": "paragraph", "text":
             f"Patient {num} is diagnosed with Lymphoplasmacytic Lymphoma (LPL) / "
             "Waldenström Macroglobulinemia (WM). Whole-exome sequencing (WES) was "
             "performed on paired tumor-normal samples. CNV analysis was conducted "
             "using CNVkit v0.9.13 (HMM segmentation), and BAF was extracted from "
             f"{p['n_baf']:,} germline heterozygous SNPs."},
            {"type": "spacer"},
            {"type": "heading", "text": "2. Summary of Key Findings"},
            {"type": "table", "headers": ["Metric", "Value"], "col_x": [0.06, 0.45],
             "rows": [
                 ["Total segments", f"{p['total_segments']:,}"],
                 ["Fraction of genome altered", f"{p['frac_altered']:.1%}"],
                 ["PASS somatic variants", f"{p['pass_variants']:,}"],
                 ["TMB", f"{p['tmb']} mut/Mb"],
                 ["Estimated tumor purity", f"{p['purity']}"],
                 ["Estimated ploidy", f"{p['ploidy']}"],
                 ["BAF informative sites", f"{p['n_baf']:,}"],
                 ["Altered protein-coding genes", f"{p['n_altered_genes']:,}"],
             ]},
            {"type": "spacer"},
            {"type": "heading", "text": "3. Comparison to Known LPL/WM Genomic Features"},
            {"type": "paragraph", "text":
             f"Below we compare Patient {num}'s CNV profile against the major "
             "recurrent genomic aberrations described in LPL/WM."},
        ], page_num=1)

        # PAGE 2
        ca = p["chrom_alt"]
        sections_p2 = [
            {"type": "heading", "text": "3.1  del(6q) — The Hallmark CNV of LPL/WM"},
            {"type": "paragraph", "text":
             "Deletion of 6q is reported in 27–50% of LPL/WM patients. Key genes: "
             "TNFAIP3, IBTK, BCLAF1."},
            {"type": "paragraph", "text":
             f"FINDING: {'PRESENT' if p['del6q_present'] else 'ABSENT'}. "
             f"Total 6q loss: {p['del6q_loss_mb']} Mb. "
             f"Overall chr6: gain={ca['chr6']['gain_mb']}Mb, loss={ca['chr6']['loss_mb']}Mb."},
            {"type": "table", "headers": ["Gene", "Chr", "CN", "log2", "State"],
             "col_x": [0.08, 0.28, 0.42, 0.52, 0.68],
             "rows": [[g, "chr6q", str(gs[g]["cn"]), str(gs[g]["log2"]), gs[g]["state"]]
                      for g in ["IBTK", "TNFAIP3", "BCLAF1"]]},
            {"type": "spacer"},
            {"type": "heading", "text": "3.2  Chromosome 3 Gains (3q13–q28)"},
            {"type": "paragraph", "text":
             f"FINDING: Chr3 gain={ca['chr3']['gain_mb']}Mb ({ca['chr3']['gain_pct']}%). "
             f"{'PRESENT — consistent with 3q gains reported in 10–17% of patients.' if ca['chr3']['gain_mb'] > 1 else 'Minimal gains detected.'}"},
            {"type": "spacer"},
            {"type": "heading", "text": "3.3  Chromosome 18q Gains"},
            {"type": "paragraph", "text":
             f"FINDING: Chr18 gain={ca['chr18']['gain_mb']}Mb ({ca['chr18']['gain_pct']}%). "
             f"{'PRESENT — consistent with 18q gains.' if ca['chr18']['gain_mb'] > 1 else 'Minimal gains detected.'}"},
            {"type": "spacer"},
            {"type": "heading", "text": "3.4  13q Deletion"},
            {"type": "paragraph", "text":
             f"FINDING: Chr13 loss={ca['chr13']['loss_mb']}Mb ({ca['chr13']['loss_pct']}%). "
             f"{'Deletions detected.' if ca['chr13']['loss_mb'] > 0.5 else 'No significant deletions.'}"},
            {"type": "spacer"},
            {"type": "heading", "text": "3.5  17p Deletion (TP53)"},
            {"type": "paragraph", "text":
             f"FINDING: TP53 CN={gs['TP53']['cn']}, log2={gs['TP53']['log2']}, "
             f"state={gs['TP53']['state']}. "
             f"{'17p deletion DETECTED — associated with poor prognosis.' if gs['TP53']['cn'] < 2 else 'No 17p deletion — favorable.'}"},
        ]
        text_page(pdf, f"Patient {num} — CNV Analysis in the Context of LPL/WM",
                  sections_p2, page_num=2)

        # PAGE 3
        gene_rows = [[g, gs[g].get("cn","?"), str(gs[g].get("log2","")),
                       gs[g].get("state",""),
                       "NF-κB" if g=="MYD88" else
                       "WM prog." if g=="CXCR4" else
                       "Notch" if g=="NOTCH2" else
                       "B-cell" if g=="BCL6" else
                       "6q TSG" if g in ["IBTK","TNFAIP3","BCLAF1"] else
                       "Favorable" if g=="TP53" else "—"]
                      for g in LPL_KEY_GENES]
        # Mark altered genes
        for row in gene_rows:
            if row[1] != 2 and row[1] != "N/A" and row[1] != "?":
                row[3] = row[3] + "***"

        sections_p3 = [
            {"type": "heading", "text": "3.6  MYD88 and Correlated CNVs"},
            {"type": "paragraph", "text":
             f"FINDING: MYD88 CN={gs['MYD88']['cn']}, state={gs['MYD88']['state']}. "
             f"MAP3K14 CN={gs['MAP3K14']['cn']}, state={gs['MAP3K14']['state']}."},
        ]
        if gs["MYD88"]["cn"] != 2:
            if gs["MYD88"]["cn"] < 2:
                sections_p3.append({"type": "paragraph", "text":
                    "MYD88 shows copy number LOSS — an atypical finding. This may "
                    "represent LOH with deletion of the wild-type allele, enriching "
                    "for the mutant MYD88 L265P allele."})
            else:
                sections_p3.append({"type": "paragraph", "text":
                    "MYD88 shows copy number GAIN — potentially amplifying the "
                    "mutant allele's NF-κB signaling."})

        sections_p3.extend([
            {"type": "spacer"},
            {"type": "heading", "text": "3.7  Key LPL/WM Gene Status"},
            {"type": "table",
             "headers": ["Gene", "CN", "log2", "State", "Pathway"],
             "col_x": [0.06, 0.22, 0.34, 0.48, 0.72],
             "rows": [[str(x) for x in row] for row in gene_rows]},
        ])

        # Altered cancer genes beyond LPL key genes
        other_altered = [g for g in p["altered_cancer_genes"]
                         if g["gene"] not in LPL_KEY_GENES]
        if other_altered:
            sections_p3.extend([
                {"type": "spacer"},
                {"type": "heading", "text": "3.8  Other Altered Cancer Genes"},
                {"type": "table",
                 "headers": ["Gene", "CN", "log2", "State"],
                 "col_x": [0.08, 0.30, 0.45, 0.62],
                 "rows": [[g["gene"], str(g["cn"]), str(g["log2"]), g["state"]]
                          for g in other_altered[:15]]},
            ])

        text_page(pdf, f"Patient {num} — CNV Analysis in the Context of LPL/WM",
                  sections_p3, page_num=3)

        # PAGE 4
        ca = p["chrom_alt"]
        sections_p4 = [
            {"type": "heading", "text": "4. Unique Characteristics"},
        ]
        for u in p["unique"]:
            sections_p4.append({"type": "bullet", "text": u})

        # Summary table
        sections_p4.extend([
            {"type": "spacer"},
            {"type": "heading", "text": "5. Summary Comparison Table"},
            {"type": "table",
             "headers": ["Feature", "LPL/WM Literature", f"Patient {num}"],
             "col_x": [0.06, 0.32, 0.64],
             "rows": [
                 ["del(6q)", "27–50%",
                  f"Present ({p['del6q_loss_mb']}Mb)" if p["del6q_present"]
                  else f"Absent (focal {p['del6q_loss_mb']}Mb)"],
                 ["3q gain", "10–17%",
                  f"Present ({ca['chr3']['gain_mb']}Mb)" if ca['chr3']['gain_mb']>1
                  else "Minimal"],
                 ["18q gain", "10–17%",
                  f"Present ({ca['chr18']['gain_mb']}Mb)" if ca['chr18']['gain_mb']>1
                  else "Minimal"],
                 ["13q del", "~11%",
                  f"Present ({ca['chr13']['loss_mb']}Mb)" if ca['chr13']['loss_mb']>0.5
                  else "Absent"],
                 ["del(17p)/TP53", "~7%",
                  f"CN={gs['TP53']['cn']}" + (" (deleted)" if gs['TP53']['cn']<2 else " (intact)")],
                 ["MYD88", "Mut >90%",
                  f"CN={gs['MYD88']['cn']} ({gs['MYD88']['state']})"],
                 ["CXCR4", "Mut 30–40%",
                  f"CN={gs['CXCR4']['cn']} ({gs['CXCR4']['state']})"],
                 ["MAP3K14", "Amp in R/R",
                  f"CN={gs['MAP3K14']['cn']} ({gs['MAP3K14']['state']})"],
                 ["chrX loss", "Not typical",
                  f"{ca['chrX']['loss_pct']}% lost" if ca['chrX']['loss_pct']>5
                  else "Intact"],
             ] + ([["chrY status", "Male patient",
                   f"gain={ca['chrY']['gain_pct']}% loss={ca['chrY']['loss_pct']}%"
                   if 'chrY' in ca else "N/A"]] if p.get("is_male") else []) + [
                 ["TMB", "Typically low", f"{p['tmb']} mut/Mb"],
             ]},
            {"type": "spacer"},
            {"type": "heading", "text": "6. Conclusions"},
            {"type": "paragraph", "text":
             f"Patient {num} presents a genomic profile with "
             f"{'both typical and atypical' if len(p['unique']) > 2 else 'several notable'} "
             f"features of LPL/WM. {p['frac_altered']:.1%} of the genome is copy-number "
             f"altered. "
             + (f"The presence of del(6q) is consistent with the LPL/WM hallmark. "
                if p["del6q_present"] else
                "The absence of a large 6q deletion places this patient in the minority. ")
             + f"TMB is {p['tmb']} mut/Mb"
             + (", which is unusually high for LPL/WM. " if p["tmb"]>=10 else ". ")
             + "Cross-referencing with somatic mutation data (MYD88 L265P, CXCR4 WHIM) "
             "and immunohistochemistry is recommended."},
        ])
        text_page(pdf, f"Patient {num} — CNV Analysis in the Context of LPL/WM",
                  sections_p4, page_num=4)

    print(f"  Saved: {out_path}")


def generate_depth_baf_plot(patient_name, data_dir, out_png, out_pdf):
    """Generate the ASCAT-style depth ratio + BAF summary plot."""
    pdir = os.path.join(data_dir, patient_name)
    num = patient_name.replace("Patient_", "")

    is_male = patient_name in MALE_PATIENTS
    chroms = CHROM_ORDER if is_male else [c for c in CHROM_ORDER if c != "chrY"]

    cnr = pd.read_csv(os.path.join(pdir, "tumor.cnr"), sep="\t")
    cns = pd.read_csv(os.path.join(pdir, "tumor.cns"), sep="\t")
    call_cns = pd.read_csv(os.path.join(pdir, "tumor.call.cns"), sep="\t")

    for df in [cnr, cns, call_cns]:
        df.drop(df[~df["chromosome"].isin(chroms)].index, inplace=True)

    baf_file = os.path.join(pdir, "baf_data.tsv")
    has_baf = os.path.exists(baf_file)
    baf = pd.read_csv(baf_file, sep="\t") if has_baf else pd.DataFrame()
    if has_baf:
        baf = baf[baf["chromosome"].isin(chroms)].copy()
        has_baf = len(baf) > 0

    # Genomic offsets
    offsets = {}; cum = 0; starts = {}; mids = {}
    for c in chroms:
        offsets[c] = cum; starts[c] = cum
        mids[c] = cum + CHROM_SIZES[c]/2; cum += CHROM_SIZES[c]
    genome_len = cum

    cnr["abs_pos"] = cnr["chromosome"].map(offsets) + (cnr["start"]+cnr["end"])/2
    cns["abs_start"] = cns["chromosome"].map(offsets) + cns["start"]
    cns["abs_end"] = cns["chromosome"].map(offsets) + cns["end"]
    call_cns["abs_start"] = call_cns["chromosome"].map(offsets) + call_cns["start"]
    call_cns["abs_end"] = call_cns["chromosome"].map(offsets) + call_cns["end"]
    if has_baf:
        baf["abs_pos"] = baf["chromosome"].map(offsets) + baf["position"]

    # BAF segments
    baf_segs = []
    if has_baf:
        for _, seg in call_cns.iterrows():
            mask = (baf["chromosome"]==seg["chromosome"]) & \
                   (baf["position"]>=seg["start"]) & (baf["position"]<seg["end"])
            sites = baf[mask]
            if len(sites)>=3:
                mb = sites["tumor_baf"].apply(lambda x: min(x,1-x)).median()
                baf_segs.append({"abs_start": seg["abs_start"], "abs_end": seg["abs_end"],
                                 "upper": 1-mb, "lower": mb, "cn": seg["cn"]})

    # Subsample
    np.random.seed(42)
    mx = 60000
    cnr_p = cnr.sample(n=min(mx,len(cnr))).sort_values("abs_pos")
    baf_p = baf.sample(n=min(mx,len(baf))).sort_values("abs_pos") if has_baf else baf

    fig, (ax_b, ax_d) = plt.subplots(2, 1, figsize=(18, 7), height_ratios=[1,1],
                                      sharex=True, gridspec_kw={"hspace": 0.06})

    for ax in [ax_b, ax_d]:
        for idx, c in enumerate(chroms):
            xs, xe = starts[c], starts[c]+CHROM_SIZES[c]
            ax.axvspan(xs, xe, color="#E8E8F0" if idx%2==0 else "#F8F8FF",
                       alpha=0.6, zorder=0)
            if idx>0: ax.axvline(xs, color="#AAA", linewidth=0.3, zorder=1)

    # BAF
    if has_baf:
        ax_b.scatter(baf_p["abs_pos"], baf_p["tumor_baf"], c="#3333AA", s=1.8,
                     alpha=0.5, rasterized=True, zorder=2, edgecolors="none")
    for seg in baf_segs:
        lw = 3.0 if seg["cn"]!=2 else 2.0
        ax_b.plot([seg["abs_start"],seg["abs_end"]], [seg["upper"]]*2,
                  color="#CC0000", linewidth=lw, solid_capstyle="butt", zorder=4)
        ax_b.plot([seg["abs_start"],seg["abs_end"]], [seg["lower"]]*2,
                  color="#0055CC", linewidth=lw, solid_capstyle="butt", zorder=4)

    ax_b.axhline(0.5, color="black", linewidth=0.4, alpha=0.3)
    ax_b.set_ylabel("BAF", fontsize=13, fontweight="bold")
    ax_b.set_ylim(-0.03, 1.03); ax_b.set_yticks([0,0.25,0.5,0.75,1.0])
    ax_b.set_title(f"Patient {num} — LPL WES: Copy Number & B-Allele Frequency",
                   fontsize=14, fontweight="bold", pad=12)

    # Depth ratio
    ax_d.scatter(cnr_p["abs_pos"], cnr_p["log2"], c="#777", s=1.2, alpha=0.3,
                 rasterized=True, zorder=2, edgecolors="none")
    for _, seg in cns.iterrows():
        c = "#CC0000" if seg["log2"]>0.15 else ("#0055CC" if seg["log2"]<-0.15 else "#CC0000")
        lw = 3.0 if abs(seg["log2"])>0.15 else 2.0
        ax_d.plot([seg["abs_start"],seg["abs_end"]], [seg["log2"]]*2,
                  color=c, linewidth=lw, solid_capstyle="butt", zorder=4)

    ax_d.axhline(0, color="black", linewidth=0.4, alpha=0.3)
    ax_d.set_ylabel("Depth Ratio", fontsize=13, fontweight="bold")
    ax_d.set_ylim(-2, 2); ax_d.set_yticks([-2,-1,0,1,2])
    ax_d.set_xlim(0, genome_len)
    labels = [c.replace("chr","") for c in chroms]
    ax_d.set_xticks([mids[c] for c in chroms])
    ax_d.set_xticklabels(labels, fontsize=8, fontweight="bold")
    ax_d.tick_params(axis="x", length=0, pad=5)

    for ax in [ax_b, ax_d]:
        for sp in ax.spines.values(): sp.set_linewidth(0.8); sp.set_color("#333")

    plt.subplots_adjust(left=0.05, right=0.98, top=0.93, bottom=0.06)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved: {out_png}")


if __name__ == "__main__":
    patients = sys.argv[1:] if len(sys.argv) > 1 else []
    if not patients:
        print("Usage: python generate_patient_analysis_pdf.py Patient_2 Patient_3 ...")
        sys.exit(1)

    for patient in patients:
        num = patient.replace("Patient_", "")
        pdir = os.path.join(DATA_DIR, patient)

        if not os.path.exists(pdir):
            print(f"SKIP {patient}: data directory not found at {pdir}")
            continue

        print(f"\n=== Processing {patient} ===")

        # Depth+BAF plot
        out_png = os.path.join(pdir, f"CNV_LPL_{num} Depth_BAF_Summary.png")
        out_pdf = os.path.join(pdir, f"CNV_LPL_{num} Depth_BAF_Summary.pdf")
        print(f"  Generating Depth+BAF plot...")
        generate_depth_baf_plot(patient, DATA_DIR, out_png, out_pdf)

        # Analysis PDF
        print(f"  Analyzing CNV vs LPL/WM features...")
        findings = analyze_patient(patient, DATA_DIR)
        pdf_path = os.path.join(pdir, f"patient_{num}_analysis.pdf")
        generate_pdf(findings, pdf_path)

    print("\nAll done.")
