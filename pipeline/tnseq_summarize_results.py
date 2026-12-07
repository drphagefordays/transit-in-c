#!/usr/bin/env python3
"""
Comprehensive Post-Pipeline TnSeq Summary, Receptor Prediction & Visualization Suite.
Compatible with Python 3.8+ (transit conda env: numpy, pandas, scipy, matplotlib).

Generates in <outdir>/06_summary/:
  - sequencing_and_saturation_qc.tsv
  - control_saturation_benchmark.tsv
  - curated_panel_coverage_audit.tsv
  - site_level_clone_enrichment.tsv
  - predicted_receptors_and_host_factors.tsv
  - go_enrichment_summary.tsv
  - 01_sequencing_and_tpp_qc.png (+ .pdf)
  - 02_control_saturation_and_qc.png (+ .pdf)
  - 03_volcano_and_manhattan.png (+ .pdf)
  - 04_host_factor_heatmap.png (+ .pdf)
  - 05_go_enrichment_dotplot.png (+ .pdf)
  - 06_site_level_volcano_and_top_clones.png (+ .pdf)
  - summary_report.md
"""

import argparse
import csv
import glob
import math
import os
import re
import zipfile
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------

def load_samples(samples_tsv: Path):
    rows = []
    with samples_tsv.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if parts[0] == "sample_id":
                continue
            sid = parts[0].strip()
            cond = parts[1].strip() if len(parts) > 1 else ""
            r1 = parts[2].strip() if len(parts) > 2 else ""
            r2 = parts[3].strip() if len(parts) > 3 else ""
            rows.append({"sample_id": sid, "condition": cond, "r1": r1, "r2": r2})
    return rows


def load_ngi_sample_info(path: Path):
    info = {}
    if not path or not path.exists():
        return info
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        header = None
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if not header:
                header = parts
                continue
            if len(parts) >= 5:
                user_id = parts[1].strip()
                info[user_id] = {
                    "ngi_id": parts[0].strip(),
                    "mreads": _to_float(parts[3]),
                    "q30_pct": _to_float(parts[4]),
                }
    return info


def parse_fastqc_zip(zip_path: Path):
    res = {"total_seqs": None, "gc_pct": None, "seq_len": "", "fails": [], "warns": []}
    if not zip_path or not zip_path.exists():
        return res
    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            data_members = [m for m in zf.namelist() if m.endswith("fastqc_data.txt")]
            if not data_members:
                return res
            raw = zf.read(data_members[0]).decode("utf-8", errors="replace")
            for line in raw.splitlines():
                if line.startswith(">>") and not line.startswith(">>END_MODULE"):
                    toks = line[2:].split("\t")
                    if len(toks) == 2:
                        mod, status = toks[0].strip(), toks[1].strip().lower()
                        if status == "fail":
                            res["fails"].append(mod)
                        elif status == "warn":
                            res["warns"].append(mod)
                elif line.startswith("Total Sequences\t"):
                    res["total_seqs"] = _to_float(line.split("\t")[1])
                elif line.startswith("%GC\t"):
                    res["gc_pct"] = _to_float(line.split("\t")[1])
                elif line.startswith("Sequence length\t"):
                    res["seq_len"] = line.split("\t")[1].strip()
    except Exception:
        pass
    return res


def parse_tn_stats(stats_path: Path):
    metrics = {}
    if not stats_path or not stats_path.exists():
        return metrics
    with stats_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line.startswith("#"):
                continue
            m = re.match(r"^#\s*([A-Za-z0-9_]+)\s*[:=]\s*(.+)$", line)
            if m:
                metrics[m.group(1).strip()] = m.group(2).strip()
    return metrics


def parse_wig_coords_and_counts(wig_path: Path):
    coords = []
    counts = []
    if not wig_path or not wig_path.exists():
        return np.array([], dtype=np.int64), np.array([], dtype=np.float64)
    with wig_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] == "#" or s.startswith("variableStep") or s.startswith("fixedStep") or s.startswith("track"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                try:
                    coords.append(int(parts[0]))
                    counts.append(float(parts[1]))
                except ValueError:
                    continue
    return np.array(coords, dtype=np.int64), np.array(counts, dtype=np.float64)


def _to_float(val, default=np.nan):
    if val is None:
        return default
    s = str(val).strip()
    if not s or s.upper() in ("NA", "NAN", "NONE", "-"):
        return default
    m = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", s)
    if not m:
        return default
    try:
        return float(m.group(0))
    except ValueError:
        return default


def _extract_pct(val):
    if val is None:
        return np.nan
    m = re.search(r"\(([-+]?\d*\.?\d+)%\)", str(val))
    return float(m.group(1)) if m else np.nan


def compute_moments(arr: np.ndarray):
    if len(arr) < 3:
        return 0.0, 0.0
    m = np.mean(arr)
    d = arr - m
    m2 = np.mean(d * d)
    if m2 <= 0:
        return 0.0, 0.0
    skew = float(np.mean(d ** 3) / (m2 ** 1.5))
    kurt = float(np.mean(d ** 4) / (m2 ** 2) - 3.0)
    return skew, kurt


def compute_gene_saturation(coords: np.ndarray, counts: np.ndarray, gene_df: pd.DataFrame):
    """Map TA site coordinates to CDS intervals and compute gene-level saturation."""
    if len(coords) == 0 or gene_df.empty:
        return 0.0, 0.0, 0.0, {}
    order = np.argsort(coords)
    c_sorted = coords[order]
    v_sorted = counts[order]

    n_genes = len(gene_df)
    ge1 = 0
    ge3 = 0
    ge5 = 0
    gene_means = {}

    for row in gene_df.itertuples(index=False):
        s_idx = int(np.searchsorted(c_sorted, row.start, side="left"))
        e_idx = int(np.searchsorted(c_sorted, row.end, side="right"))
        sub = v_sorted[s_idx:e_idx]
        hits = int(np.sum(sub > 0))
        if hits >= 1:
            ge1 += 1
        if hits >= 3:
            ge3 += 1
        if hits >= 5:
            ge5 += 1
        gene_means[row.locus_tag] = float(np.mean(sub)) if len(sub) > 0 else 0.0

    return 100.0 * ge1 / n_genes, 100.0 * ge3 / n_genes, 100.0 * ge5 / n_genes, gene_means


def parse_transit_resampling(dat_path: Path):
    """Parse TRANSIT resampling .dat file into a standardized DataFrame."""
    if not dat_path or not dat_path.exists():
        return pd.DataFrame()
    header = None
    rows = []
    with dat_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                # TRANSIT sometimes puts column names on last comment line starting with #Orf
                stripped = line.lstrip("#").strip()
                if stripped.startswith("Orf\t") or stripped.startswith("ORF\t"):
                    header = [c.strip() for c in stripped.split("\t")]
                continue
            parts = line.rstrip("\r\n").split("\t")
            if not parts or not parts[0].strip():
                continue
            if header is None and parts[0].strip().lower() in ("orf", "gene"):
                header = [c.strip() for c in parts]
                continue
            rows.append(parts)

    if not rows:
        return pd.DataFrame()
    if header is None:
        # Standard TRANSIT resampling columns (11 cols)
        header = [
            "Orf", "Name", "Desc", "Sites", "Mean_Ctrl", "Mean_Exp",
            "log2FC", "Sum_Ctrl", "Sum_Exp", "Delta_Mean", "p_value", "Adj_p_value"
        ][:len(rows[0])]

    # Align row lengths to header
    n_cols = len(header)
    clean_rows = [r[:n_cols] + [""] * max(0, n_cols - len(r)) for r in rows]
    df = pd.DataFrame(clean_rows, columns=header)

    # Normalize key column names
    col_map = {}
    for c in df.columns:
        cl = c.lower().replace(" ", "_").replace("-", "_")
        if cl in ("orf", "orf_id", "locus_tag"):
            col_map[c] = "Orf"
        elif cl in ("name", "gene"):
            col_map[c] = "Name"
        elif cl in ("desc", "description"):
            col_map[c] = "Desc"
        elif cl in ("sites", "num_sites", "ta_sites"):
            col_map[c] = "Sites"
        elif "mean" in cl and ("ctrl" in cl or "1" in cl):
            col_map[c] = "Mean_Ctrl"
        elif "mean" in cl and ("exp" in cl or "2" in cl):
            col_map[c] = "Mean_Exp"
        elif "log2" in cl or cl == "lfc":
            col_map[c] = "log2FC"
        elif cl in ("p_value", "pval", "p_val"):
            col_map[c] = "p_value"
        elif "adj" in cl or "qval" in cl or "q_val" in cl or "padj" in cl:
            col_map[c] = "Adj_p_value"
    df = df.rename(columns=col_map)

    for num_col in ("Sites", "Mean_Ctrl", "Mean_Exp", "log2FC", "p_value", "Adj_p_value"):
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce")
    return df


def parse_go_dat(dat_path: Path, method_label: str):
    """Parse TRANSIT pathway_enrichment .dat output (ONT, FET, GSEA) using exact TRANSIT column layouts."""
    rows = []
    if not dat_path or not dat_path.exists():
        return rows
    header = None
    with dat_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            raw = line.rstrip("\r\n")
            if not raw:
                continue
            if raw.startswith("#"):
                s = raw.lstrip("#").strip()
                if s.startswith("pathway\t") or s.startswith("GO_term\t"):
                    header = [c.strip() for c in s.split("\t")]
                continue
            parts = raw.split("\t")
            # ONT writes header without leading '#'
            if header is None and parts[0].strip() in ("GO_term", "pathway"):
                header = [c.strip() for c in parts]
                continue
            if len(parts) < 5:
                continue
            if header is None:
                if method_label == "GSEA":
                    header = ["pathway", "description", "num_genes", "mean_rank", "GSEA_NES(normalized_enrichment_score)", "pval", "qval", "genes"]
                elif method_label == "ONT":
                    header = ["GO_term", "description", "total_orfs", "orfs_in_GO", "orfs_in_parents", "hits_in_parents", "hits", "GO_in_hits", "num_parent_nodes", "enrichment", "pval", "qval", "genes_in_intersection_of_hits_and_GO_term"]
                else:
                    header = ["pathway", "total_genes(M)", "genes_in_path(n)", "significant_genes(N)", "signif_genes_in_path(k)", "expected", "k+PC", "n_adj_by_PC", "enrichement", "pval", "qval", "description", "genes"]
            rec = {}
            for i, col in enumerate(header):
                if i < len(parts):
                    rec[col] = parts[i].strip()
            go_id = rec.get("pathway") or rec.get("GO_term") or parts[0]
            desc = rec.get("description") or ""
            pval = _to_float(rec.get("pval"))
            qval = _to_float(rec.get("qval"))
            # Enrichment / NES score (note TRANSIT spells 'enrichement' in FET)
            score = np.nan
            for k in ("enrichment", "enrichement", "GSEA_NES(normalized_enrichment_score)"):
                if k in rec:
                    score = _to_float(rec[k])
                    break
            # Hit gene count
            n_genes = 0
            for k in ("signif_genes_in_path(k)", "GO_in_hits", "num_genes"):
                if k in rec:
                    val = _to_float(rec[k])
                    if not np.isnan(val):
                        n_genes = int(val)
                    break
            genes_str = rec.get("genes") or rec.get("genes_in_intersection_of_hits_and_GO_term") or ""
            rows.append({
                "Method": method_label,
                "GO_ID": go_id,
                "Description": desc,
                "Gene_Count": n_genes,
                "Score_or_NES": score,
                "p_value": pval,
                "q_value": qval,
                "Genes": genes_str[:200],
            })
    return rows


# ---------------------------------------------------------------------------
# Plotting functions
# ---------------------------------------------------------------------------

def save_fig(fig, out_base: Path):
    fig.savefig(str(out_base) + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(str(out_base) + ".pdf", bbox_inches="tight")
    plt.close(fig)


def plot_01_sequencing_and_tpp_qc(qc_df: pd.DataFrame, out_dir: Path):
    sub = qc_df[qc_df["Sample"] != "POOLED_CTRL"].copy()
    if sub.empty:
        return
    samples = sub["Sample"].tolist()
    conds = sub["Condition"].tolist()
    colors = ["#2b6cb0" if c == "ctrl" else "#c53030" for c in conds]
    x = np.arange(len(samples))

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))

    # Panel A: Raw Reads (M) + Q30%
    raw_m = sub["Raw_Reads_M"].fillna(sub["Total_Reads_TPP"] / 1e6).fillna(0.0).values
    axes[0].bar(x, raw_m, color=colors, alpha=0.88, edgecolor="black", linewidth=0.6)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(samples, rotation=30, ha="right")
    axes[0].set_ylabel("Read Pairs (Millions)")
    axes[0].set_title("A. Raw Sequencing Depth (Blue=Ctrl, Red=Exp)")
    if sub["Q30_Pct"].notna().any():
        ax2 = axes[0].twinx()
        ax2.plot(x, sub["Q30_Pct"].values, "ko--", markersize=5, label="% >= Q30")
        ax2.set_ylim(0, 105)
        ax2.set_ylabel("% Bases >= Q30")

    # Panel B: TPP Processing Funnel (Mapped Reads vs Unique Templates)
    mapped_m = (sub["Mapped_Reads"].fillna(0.0) / 1e6).values
    tmpl_m = (sub["Total_Templates"].fillna(0.0) / 1e6).values
    w = 0.36
    axes[1].bar(x - w / 2, mapped_m, width=w, color="#4a5568", label="Mapped Reads (M)")
    axes[1].bar(x + w / 2, tmpl_m, width=w, color="#38a169", label="Unique UMI Templates (M)")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(samples, rotation=30, ha="right")
    axes[1].set_ylabel("Count (Millions)")
    axes[1].set_title("B. TPP Mapping & UMI Template Collapse")
    axes[1].legend(frameon=False, fontsize=8)

    # Panel C: Primer-dimer & Vector Contamination %
    primer_p = sub["Primer_Pct"].fillna(0.0).values
    vector_p = sub["Vector_Pct"].fillna(0.0).values
    axes[2].bar(x - w / 2, primer_p, width=w, color="#dd6b20", label="Primer-dimer (%)")
    axes[2].bar(x + w / 2, vector_p, width=w, color="#805ad5", label="Vector/Phage (%)")
    axes[2].axhline(10.0, color="#dd6b20", linestyle="--", linewidth=0.8, alpha=0.7)
    axes[2].axhline(5.0, color="#805ad5", linestyle=":", linewidth=0.8, alpha=0.7)
    axes[2].set_xticks(x)
    axes[2].set_xticklabels(samples, rotation=30, ha="right")
    axes[2].set_ylabel("Percentage of Reads (%)")
    axes[2].set_title("C. Primer-Dimer & Vector Contamination")
    axes[2].legend(frameon=False, fontsize=8)

    fig.suptitle("Raw Sequencing & TPP Preprocessing QC", fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_fig(fig, out_dir / "01_sequencing_and_tpp_qc")


def plot_02_control_saturation_and_qc(qc_df: pd.DataFrame, wig_data: dict, pooled_ctrl_coords: np.ndarray, pooled_ctrl_counts: np.ndarray, out_dir: Path):
    fig, axes = plt.subplots(2, 2, figsize=(15, 10))

    # Panel A: TA-Site Density & Gene-Level Saturation (>=1, >=3, >=5 TA hits)
    labels = qc_df["Sample"].tolist()
    x = np.arange(len(labels))
    w = 0.2
    axes[0, 0].bar(x - 1.5 * w, qc_df["TA_Density_Pct"].values, width=w, color="#2b6cb0", label="TA Sites Hit (%)")
    axes[0, 0].bar(x - 0.5 * w, qc_df["Genes_ge1_TA_Pct"].values, width=w, color="#319795", label="Genes >=1 TA (%)")
    axes[0, 0].bar(x + 0.5 * w, qc_df["Genes_ge3_TA_Pct"].values, width=w, color="#68d391", label="Genes >=3 TAs (%)")
    axes[0, 0].bar(x + 1.5 * w, qc_df["Genes_ge5_TA_Pct"].values, width=w, color="#ecc94b", label="Genes >=5 TAs (%)")
    axes[0, 0].axhline(35.0, color="red", linestyle="--", linewidth=0.9, label="TRANSIT Min (35%)")
    axes[0, 0].axhline(85.7, color="#2f855a", linestyle=":", linewidth=1.1, label="Rifat et al. 2021 (85.7%)")
    axes[0, 0].set_xticks(x)
    axes[0, 0].set_xticklabels(labels, rotation=30, ha="right")
    axes[0, 0].set_ylim(0, 108)
    axes[0, 0].set_ylabel("Percentage (%)")
    axes[0, 0].set_title("A. TA-Site & Gene-Level Insertion Saturation")
    axes[0, 0].legend(frameon=False, fontsize=8, ncol=2)

    # Panel B: TRANSIT-style Geometric QQ-Plot (Pooled Ctrl vs first Exp)
    ctrl_nz = pooled_ctrl_counts[pooled_ctrl_counts > 0]
    if len(ctrl_nz) > 10:
        q_probs = np.linspace(0.01, 0.99, 200)
        emp_q = np.quantile(ctrl_nz, q_probs)
        p_geom = 1.0 / np.mean(ctrl_nz)
        theo_q = stats.geom.ppf(q_probs, p_geom)
        axes[0, 1].scatter(emp_q, theo_q, s=10, alpha=0.75, color="#2b6cb0", label="Pooled Control")
        lim = max(np.max(emp_q), np.max(theo_q))
        axes[0, 1].plot([0, lim], [0, lim], "k--", linewidth=1.0, label="y = x (Geometric)")
    # Overlay representative experimental sample if available
    exp_rows = qc_df[qc_df["Condition"] == "exp"]
    if not exp_rows.empty:
        exp_sid = exp_rows.iloc[0]["Sample"]
        if exp_sid in wig_data:
            exp_nz = wig_data[exp_sid][1]
            exp_nz = exp_nz[exp_nz > 0]
            if len(exp_nz) > 10:
                q_probs = np.linspace(0.01, 0.99, 200)
                emp_e = np.quantile(exp_nz, q_probs)
                theo_e = stats.geom.ppf(q_probs, 1.0 / np.mean(exp_nz))
                axes[0, 1].scatter(emp_e, theo_e, s=10, alpha=0.65, color="#c53030", label=f"Exp ({exp_sid})")
    axes[0, 1].set_xlabel("Empirical Non-Zero Template Quantiles")
    axes[0, 1].set_ylabel("Theoretical Geometric Quantiles")
    axes[0, 1].set_title("B. Geometric QQ-Plot (Skew Diagnostic)")
    axes[0, 1].legend(frameon=False, fontsize=8)

    # Panel C: Rank-Ordered Read Count Curve (log10) — Jackpotting Check
    for row in qc_df[qc_df["Sample"] != "POOLED_CTRL"].itertuples(index=False):
        sid = row.Sample
        if sid not in wig_data:
            continue
        cnt = np.sort(wig_data[sid][1])[::-1]
        cnt = cnt[cnt > 0]
        if len(cnt) == 0:
            continue
        col = "#2b6cb0" if row.Condition == "ctrl" else "#c53030"
        axes[1, 0].plot(np.arange(1, len(cnt) + 1), cnt, color=col, alpha=0.75, linewidth=1.2, label=f"{sid} (max={int(cnt[0]):,})")
    axes[1, 0].set_xscale("log")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xlabel("TA Site Rank (log10)")
    axes[1, 0].set_ylabel("Unique Template Count (log10)")
    axes[1, 0].set_title("C. Rank-Ordered Template Counts (Jackpotting Check)")
    axes[1, 0].legend(frameon=False, fontsize=7.5)

    # Panel D: Chromosomal Insertion Density Track (25 kb sliding window, Pooled Controls)
    if len(pooled_ctrl_coords) > 0:
        max_coord = int(np.max(pooled_ctrl_coords))
        win = 25000
        bins = np.arange(0, max_coord + win, win)
        tot_per_bin, _ = np.histogram(pooled_ctrl_coords, bins=bins)
        hit_per_bin, _ = np.histogram(pooled_ctrl_coords[pooled_ctrl_counts > 0], bins=bins)
        dens = np.where(tot_per_bin > 0, 100.0 * hit_per_bin / tot_per_bin, 0.0)
        centers_mb = (bins[:-1] + win / 2.0) / 1e6
        axes[1, 1].fill_between(centers_mb, dens, color="#2b6cb0", alpha=0.35)
        axes[1, 1].plot(centers_mb, dens, color="#2b6cb0", linewidth=1.0)
        axes[1, 1].axhline(float(np.mean(dens)), color="black", linestyle="--", linewidth=0.9, label=f"Mean: {np.mean(dens):.1f}%")
        axes[1, 1].set_ylim(0, 105)
        axes[1, 1].set_xlabel("ATCC 19977 Chromosome Position (Mb)")
        axes[1, 1].set_ylabel("TA Sites Hit (%) per 25 kb")
        axes[1, 1].set_title("D. Pooled Control Saturation Across ATCC 19977 Chromosome")
        axes[1, 1].legend(frameon=False, fontsize=8)

    fig.suptitle("Control Library Saturation & Dominant-Mutant Skew Diagnostics", fontsize=13, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, out_dir / "02_control_saturation_and_qc")


def plot_03_volcano_and_manhattan(merged_df: pd.DataFrame, out_dir: Path):
    if merged_df.empty:
        return
    df = merged_df.copy()
    df["neg_log10_q"] = -np.log10(df["Adj_p_value"].clip(lower=1e-6).fillna(1.0))
    df["signed_score"] = df["neg_log10_q"] * np.sign(df["log2FC"].fillna(0.0))
    df["pos_mb"] = pd.to_numeric(df["start"], errors="coerce").fillna(0.0) / 1e6

    fig, axes = plt.subplots(1, 2, figsize=(16, 5.8))

    # Color map by Classification
    palette = {
        "Curated_Host_Factor": "#d69e2e",
        "Predicted_Surface_Receptor": "#c53030",
        "Predicted_PostEntry_HostFactor": "#dd6b20",
        "Depleted_Sensitizing": "#2b6cb0",
        "NS": "#cbd5e0",
    }
    sizes = {
        "Curated_Host_Factor": 55,
        "Predicted_Surface_Receptor": 40,
        "Predicted_PostEntry_HostFactor": 30,
        "Depleted_Sensitizing": 24,
        "NS": 8,
    }

    # Panel A: Volcano
    for cls in ["NS", "Depleted_Sensitizing", "Predicted_PostEntry_HostFactor", "Predicted_Surface_Receptor", "Curated_Host_Factor"]:
        sub = df[df["Hit_Class"] == cls]
        if sub.empty:
            continue
        axes[0].scatter(
            sub["log2FC"].values,
            sub["neg_log10_q"].values,
            c=palette[cls],
            s=sizes[cls],
            alpha=0.85 if cls != "NS" else 0.45,
            edgecolors="black" if cls == "Curated_Host_Factor" else "none",
            linewidths=0.6,
            label=f"{cls.replace('_', ' ')} (n={len(sub)})",
        )
    axes[0].axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
    axes[0].axvline(1.0, color="gray", linestyle=":", linewidth=0.8)
    axes[0].axvline(-1.0, color="gray", linestyle=":", linewidth=0.8)

    # Label top 15 enriched hits
    top_lab = df[(df["Adj_p_value"] < 0.05) & (df["log2FC"] > 0)].sort_values(["Adj_p_value", "log2FC"], ascending=[True, False]).head(15)
    for row in top_lab.itertuples(index=False):
        lbl = row.Display_Label
        axes[0].annotate(lbl, (row.log2FC, row.neg_log10_q), xytext=(4, 3), textcoords="offset points", fontsize=7.5)

    axes[0].set_xlabel("log2 Fold Change (Exp vs Control)")
    axes[0].set_ylabel("-log10(Adjusted p-value)")
    axes[0].set_title("A. Volcano Plot: Phage Challenge vs Control")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")

    # Panel B: Chromosomal Manhattan Plot (signed -log10 q)
    for cls in ["NS", "Depleted_Sensitizing", "Predicted_PostEntry_HostFactor", "Predicted_Surface_Receptor", "Curated_Host_Factor"]:
        sub = df[df["Hit_Class"] == cls]
        if sub.empty:
            continue
        axes[1].scatter(
            sub["pos_mb"].values,
            sub["signed_score"].values,
            c=palette[cls],
            s=sizes[cls],
            alpha=0.85 if cls != "NS" else 0.35,
            edgecolors="black" if cls == "Curated_Host_Factor" else "none",
            linewidths=0.6,
        )
    axes[1].axhline(-np.log10(0.05), color="#c53030", linestyle="--", linewidth=0.8)
    axes[1].axhline(np.log10(0.05), color="#2b6cb0", linestyle="--", linewidth=0.8)
    axes[1].axhline(0.0, color="black", linewidth=0.6)
    for row in top_lab.head(12).itertuples(index=False):
        axes[1].annotate(row.Display_Label, (row.pos_mb, row.signed_score), xytext=(3, 3), textcoords="offset points", fontsize=7.5)

    axes[1].set_xlabel("ATCC 19977 Chromosome Position (Mb)")
    axes[1].set_ylabel("Signed -log10(q-val)  [+ Enriched | - Depleted]")
    axes[1].set_title("B. Chromosomal Manhattan Plot (Operon & Receptor Loci)")

    fig.suptitle("Differential TnSeq Enrichment & Predicted Phage Host Factors", fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_fig(fig, out_dir / "03_volcano_and_manhattan")


def plot_04_host_factor_heatmap(merged_df: pd.DataFrame, per_sample_gene_means: dict, sample_order: list, out_dir: Path):
    if merged_df.empty or not per_sample_gene_means:
        return
    # Select top 25 enriched hits + all curated host factors present in dataset
    sig_pos = merged_df[(merged_df["Adj_p_value"] < 0.05) & (merged_df["log2FC"] > 0)].sort_values(["Adj_p_value", "log2FC"], ascending=[True, False]).head(25)
    curated = merged_df[merged_df["Curated_Category"].fillna("") != ""]
    sel = pd.concat([sig_pos, curated], ignore_index=True).drop_duplicates(subset=["Orf"])
    if sel.empty:
        sel = merged_df.sort_values("log2FC", ascending=False).head(25)
    sel = sel.head(35)

    mat = []
    ylabels = []
    for row in sel.itertuples(index=False):
        vals = [math.log10(per_sample_gene_means.get(s, {}).get(row.Orf, 0.0) + 1.0) for s in sample_order]
        mat.append(vals)
        tag = f"[{row.Hit_Class.split('_')[0]}] " if row.Hit_Class != "NS" else ""
        ylabels.append(f"{tag}{row.Display_Label}")

    mat = np.array(mat, dtype=np.float64)
    fig_h = max(5.5, 0.28 * len(ylabels) + 1.8)
    fig, ax = plt.subplots(figsize=(9.5, fig_h))
    im = ax.imshow(mat, aspect="auto", cmap="viridis")
    ax.set_xticks(np.arange(len(sample_order)))
    ax.set_xticklabels(sample_order, rotation=30, ha="right")
    ax.set_yticks(np.arange(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=8)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("log10(Mean TA Template Count + 1)")
    ax.set_title("Replicate-Level Insertion Counts: Top Enriched Hits & Curated Host-Factor Panel", fontsize=11, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, out_dir / "04_host_factor_heatmap")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment (handles NaNs safely)."""
    n = len(pvals)
    q = np.ones(n, dtype=np.float64)
    valid = np.where(~np.isnan(pvals))[0]
    m = len(valid)
    if m == 0:
        return q
    vp = pvals[valid]
    order = np.argsort(vp)
    ranked = vp[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    q[valid[order]] = adj
    return q


def run_control_saturation_and_panel_audit(
    samples: list, wig_data: dict, gene_df: pd.DataFrame, hf_df: pd.DataFrame, summary_dir: Path
):
    """Build replicate rarefaction benchmark vs Rifat et al. 2021 (85.7% TA) + curated panel coverage audit."""
    ctrl_sids = [s["sample_id"] for s in samples if s["condition"] == "ctrl" and s["sample_id"] in wig_data]
    bench_rows = []
    cum_coords = None
    cum_counts = None

    for i, sid in enumerate(ctrl_sids):
        coords, counts = wig_data[sid]
        if len(coords) == 0:
            continue
        if cum_coords is None:
            cum_coords = coords.copy()
            cum_counts = counts.copy()
            prev_hit = 0
        else:
            prev_hit = int(np.sum(cum_counts > 0))
            if len(counts) == len(cum_counts):
                cum_counts = cum_counts + counts
        cur_hit = int(np.sum(cum_counts > 0))
        new_tas = cur_hit - prev_hit
        ge1, ge3, ge5, _ = compute_gene_saturation(cum_coords, cum_counts, gene_df)
        bench_rows.append({
            "Stage": "+".join(ctrl_sids[: i + 1]),
            "N_Replicates": i + 1,
            "Total_TA_Sites": len(cum_counts),
            "Cumulative_TAs_Hit": cur_hit,
            "New_TAs_Added": new_tas,
            "TA_Saturation_Pct": round(100.0 * cur_hit / len(cum_counts), 2),
            "Genes_ge1_TA_Pct": round(ge1, 2),
            "Genes_ge3_TA_Pct": round(ge3, 2),
            "Genes_ge5_TA_Pct": round(ge5, 2),
            "Rifat2021_Ref_TA_Pct": 85.7,
            "TRANSIT_Min_TA_Pct": 35.0,
        })

    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(summary_dir / "control_saturation_benchmark.tsv", sep="\t", index=False)

    # Curated host-factor panel coverage audit (using pooled controls)
    audit_rows = []
    gene_by_rs = {r.locus_tag: r for r in gene_df.itertuples(index=False)}
    if cum_coords is not None and len(cum_coords) > 0:
        order = np.argsort(cum_coords)
        c_sorted = cum_coords[order]
        v_sorted = cum_counts[order]
        for hf in hf_df.itertuples(index=False):
            rs = str(hf.mab_rs_id).strip()
            if not rs or rs not in gene_by_rs:
                continue
            g = gene_by_rs[rs]
            s_idx = int(np.searchsorted(c_sorted, g.start, side="left"))
            e_idx = int(np.searchsorted(c_sorted, g.end, side="right"))
            sub = v_sorted[s_idx:e_idx]
            n_ta = len(sub)
            n_hit = int(np.sum(sub > 0))
            tot_tmpl = float(np.sum(sub)) if n_ta else 0.0
            status = "TESTABLE_MULTI_TA" if n_hit >= 2 else ("TESTABLE_SINGLE_TA" if n_hit == 1 else "NOT_REPRESENTED_IN_LIBRARY")
            audit_rows.append({
                "Gene": hf.gene_name,
                "MAB_ID": hf.mab_id,
                "MAB_RS_ID": rs,
                "Category": hf.category,
                "Mabs_Essentiality": hf.mabs_essentiality,
                "Total_Gene_TAs": n_ta,
                "Ctrl_TAs_Hit": n_hit,
                "Ctrl_Pooled_Templates": round(tot_tmpl, 1),
                "Library_Status": status,
            })
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(summary_dir / "curated_panel_coverage_audit.tsv", sep="\t", index=False)
    return bench_df, audit_df


def run_site_level_clone_enrichment(
    samples: list, wig_data: dict, gene_df: pd.DataFrame, hf_by_rs: dict, summary_dir: Path
):
    """Per-TA-site 3-vs-3 replicate enrichment using composition-immune DESeq2 median-of-ratios
    normalization, testing BOTH enriched (receptors/abortive triggers) and depleted (host-defense /
    GPL barrier loss sensitizing WT 19977 to phage) tails, plus core-ORF (5-90%) disruption flags."""
    ctrl_sids = [s["sample_id"] for s in samples if s["condition"] == "ctrl" and s["sample_id"] in wig_data]
    exp_sids = [s["sample_id"] for s in samples if s["condition"] == "exp" and s["sample_id"] in wig_data]
    if not ctrl_sids or not exp_sids:
        return pd.DataFrame()

    ref_coords = wig_data[ctrl_sids[0]][0]
    n_sites = len(ref_coords)
    if n_sites == 0:
        return pd.DataFrame()

    all_sids = ctrl_sids + exp_sids
    valid_sids = [s for s in all_sids if len(wig_data[s][1]) == n_sites]
    if not valid_sids:
        return pd.DataFrame()

    raw_stack = np.vstack([wig_data[s][1] for s in valid_sids])  # (n_samples, n_sites)
    # DESeq2-style median-of-ratios size factors on sites with >=10 templates in all samples
    stable_mask = np.all(raw_stack >= 10.0, axis=0)
    if np.sum(stable_mask) >= 50:
        geo_means = np.exp(np.mean(np.log(raw_stack[:, stable_mask]), axis=0))
        size_factors = np.median(raw_stack[:, stable_mask] / geo_means[None, :], axis=1)
        size_factors = np.where(size_factors > 0, size_factors, 1.0)
        norm_method = "DESeq2_median_ratio"
    else:
        totals = np.sum(raw_stack, axis=1)
        med_tot = float(np.median(totals[totals > 0])) if np.any(totals > 0) else 1.0
        size_factors = np.where(totals > 0, totals / med_tot, 1.0)
        norm_method = "total_count_fallback"

    norm_mat = {}
    raw_mat = {}
    for i, sid in enumerate(valid_sids):
        raw_mat[sid] = raw_stack[i]
        norm_mat[sid] = raw_stack[i] / size_factors[i]

    ctrl_arr = np.vstack([norm_mat[s] for s in ctrl_sids if s in norm_mat])
    exp_arr = np.vstack([norm_mat[s] for s in exp_sids if s in norm_mat])
    raw_ctrl_sum = np.sum(np.vstack([raw_mat[s] for s in ctrl_sids if s in raw_mat]), axis=0)
    raw_exp_sum = np.sum(np.vstack([raw_mat[s] for s in exp_sids if s in raw_mat]), axis=0)

    # Filter to represented insertion clones (>= 10 templates summed across either ctrl or exp)
    active_idx = np.where((raw_ctrl_sum >= 10) | (raw_exp_sum >= 10))[0]
    if len(active_idx) == 0:
        return pd.DataFrame()

    g_sorted = gene_df.sort_values("start")
    g_starts = g_sorted["start"].values
    g_ends = g_sorted["end"].values
    g_records = list(g_sorted.itertuples(index=False))

    def map_site_to_gene(coord: int):
        idx = int(np.searchsorted(g_starts, coord, side="right")) - 1
        while idx >= 0 and coord - g_starts[idx] <= 30000:
            if g_starts[idx] <= coord <= g_ends[idx]:
                g = g_records[idx]
                span = max(1, g.end - g.start)
                rel = (coord - g.start) / float(span)
                if g.strand == "-":
                    rel = 1.0 - rel
                return g, round(100.0 * rel, 1)
            idx -= 1
        return None, np.nan

    rows = []
    pvals = []
    for idx in active_idx:
        coord = int(ref_coords[idx])
        c_vals = ctrl_arr[:, idx]
        e_vals = exp_arr[:, idx]
        c_mean = float(np.mean(c_vals))
        e_mean = float(np.mean(e_vals))
        c_max = float(np.max(c_vals))
        c_min = float(np.min(c_vals))
        lfc = float(np.log2((e_mean + 1.0) / (c_mean + 1.0)))

        lc = np.log2(c_vals + 1.0)
        le = np.log2(e_vals + 1.0)
        if len(lc) >= 2 and len(le) >= 2 and (np.std(lc) > 0 or np.std(le) > 0):
            _, pv = stats.ttest_ind(le, lc, equal_var=False)
            pv = float(pv) if not np.isnan(pv) else 1.0
        else:
            pv = 1.0
        pvals.append(pv)

        n_exp_gt_ctrlmax = int(np.sum(e_vals > max(c_max, 1.0)))
        n_exp_lt_ctrlmin = int(np.sum(e_vals < c_min))

        g, rel_pct = map_site_to_gene(coord)
        orf = g.locus_tag if g else "INTERGENIC"
        leg = g.legacy_locus_tag if g else ""
        gsym = g.gene if g else ""
        prod = g.product if g else "intergenic"
        surf = (str(getattr(g, "surface_receptor_flag", "NO")) == "YES") if g else False
        surf_ev = str(getattr(g, "surface_evidence", "")) if g else ""
        defn = (str(getattr(g, "defense_barrier_flag", "NO")) == "YES") if g else False
        defn_ev = str(getattr(g, "defense_evidence", "")) if g else ""
        hf = hf_by_rs.get(orf)

        core_disrupt = (not np.isnan(rel_pct)) and (5.0 <= rel_pct <= 90.0)
        orf_region = "Core_5_90pct" if core_disrupt else ("Intergenic" if np.isnan(rel_pct) else "Terminus_Edge")

        if hf:
            site_cls = "Curated_Host_Factor"
        elif defn and lfc < 0:
            site_cls = "Defense_or_GPL_Barrier"
        elif surf:
            site_cls = "Predicted_Surface_Receptor"
        elif defn:
            site_cls = "Defense_or_GPL_Barrier"
        elif g:
            site_cls = "Intracellular_CDS"
        else:
            site_cls = "Intergenic"

        disp = f"{gsym} ({leg})" if (gsym and leg) else (leg if leg else (orf if orf != "INTERGENIC" else f"IG:{coord}"))
        rec = {
            "TA_Coord": coord,
            "Orf": orf,
            "Legacy_Locus_Tag": leg,
            "Gene": gsym,
            "Display_Label": f"{disp} @{coord}",
            "ORF_Pos_Pct": rel_pct,
            "ORF_Region": orf_region,
            "Site_Class": site_cls,
            "Norm_Method": norm_method,
            "Ctrl_Norm_Mean": round(c_mean, 2),
            "Exp_Norm_Mean": round(e_mean, 2),
            "log2FC_Norm": round(lfc, 3),
            "Welch_p_value": pv,
            "Exp_Reps_gt_CtrlMax": n_exp_gt_ctrlmax,
            "Exp_Reps_lt_CtrlMin": n_exp_lt_ctrlmin,
            "Ctrl_Raw_Sum": int(raw_ctrl_sum[idx]),
            "Exp_Raw_Sum": int(raw_exp_sum[idx]),
            "Surface_Evidence": surf_ev,
            "Defense_Evidence": defn_ev,
            "Curated_Stage": hf["stage"] if hf else "",
            "Product": prod,
        }
        for s in valid_sids:
            rec[f"Norm_{s}"] = round(float(norm_mat[s][idx]), 2)
        rows.append(rec)

    df = pd.DataFrame(rows)
    df["BH_q_value"] = bh_fdr(np.array(pvals, dtype=np.float64))
    df["Reproducible_Enriched"] = (
        (df["log2FC_Norm"] >= 1.0)
        & (df["Exp_Reps_gt_CtrlMax"] == len(exp_sids))
        & (df["Exp_Norm_Mean"] >= 20.0)
        & (df["Welch_p_value"] < 0.05)
    )
    df["Reproducible_Depleted"] = (
        (df["log2FC_Norm"] <= -1.0)
        & (df["Exp_Reps_lt_CtrlMin"] == len(exp_sids))
        & (df["Ctrl_Norm_Mean"] >= 20.0)
        & (df["Welch_p_value"] < 0.05)
    )
    df["Abs_log2FC"] = df["log2FC_Norm"].abs()
    df = df.sort_values(
        ["Reproducible_Enriched", "Reproducible_Depleted", "Welch_p_value", "Abs_log2FC"],
        ascending=[False, False, True, False],
    )
    df.to_csv(summary_dir / "site_level_clone_enrichment.tsv", sep="\t", index=False)
    return df


def plot_06_site_level_clones(site_df: pd.DataFrame, samples: list, out_dir: Path):
    if site_df.empty:
        return
    df = site_df.copy()
    df["neg_log10_p"] = -np.log10(df["Welch_p_value"].clip(lower=1e-8).fillna(1.0))

    fig, axes = plt.subplots(1, 3, figsize=(21, 6.4))

    palette = {
        "Curated_Host_Factor": "#d69e2e",
        "Predicted_Surface_Receptor": "#c53030",
        "Defense_or_GPL_Barrier": "#805ad5",
        "Intracellular_CDS": "#3182ce",
        "Intergenic": "#718096",
    }
    ns = df[~((df["Welch_p_value"] < 0.05) & (df["log2FC_Norm"].abs() >= 1.0))]
    axes[0].scatter(ns["log2FC_Norm"].values, ns["neg_log10_p"].values, c="#cbd5e0", s=8, alpha=0.45, label=f"Other Clones (n={len(ns)})")

    sig = df[(df["Welch_p_value"] < 0.05) & (df["log2FC_Norm"].abs() >= 1.0)]
    for cls in ["Intergenic", "Intracellular_CDS", "Defense_or_GPL_Barrier", "Predicted_Surface_Receptor", "Curated_Host_Factor"]:
        sub = sig[sig["Site_Class"] == cls]
        if sub.empty:
            continue
        axes[0].scatter(
            sub["log2FC_Norm"].values,
            sub["neg_log10_p"].values,
            c=palette[cls],
            s=42 if cls in ("Curated_Host_Factor", "Predicted_Surface_Receptor", "Defense_or_GPL_Barrier") else 24,
            alpha=0.88,
            edgecolors="black" if cls in ("Curated_Host_Factor", "Defense_or_GPL_Barrier") else "none",
            linewidths=0.6,
            label=f"{cls.replace('_', ' ')} (n={len(sub)})",
        )
    axes[0].axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
    axes[0].axvline(1.0, color="gray", linestyle=":", linewidth=0.8)
    axes[0].axvline(-1.0, color="gray", linestyle=":", linewidth=0.8)

    top_pos_lab = df[df["log2FC_Norm"] >= 1.0].sort_values(["Reproducible_Enriched", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, False]).head(7)
    top_neg_lab = df[df["log2FC_Norm"] <= -1.0].sort_values(["Reproducible_Depleted", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, True]).head(7)
    for r in pd.concat([top_pos_lab, top_neg_lab], ignore_index=True).itertuples(index=False):
        axes[0].annotate(r.Display_Label, (r.log2FC_Norm, r.neg_log10_p), xytext=(4, 3), textcoords="offset points", fontsize=7.0)

    axes[0].set_xlabel("Clone log2FC (Exp vs Ctrl, DESeq2 Median-Ratio)")
    axes[0].set_ylabel("-log10(Welch t-test p-value)")
    axes[0].set_title("A. Two-Tailed Clone Volcano (+ Enriched | - Depleted)")
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper left")

    ctrl_cols = [f"Norm_{s['sample_id']}" for s in samples if s["condition"] == "ctrl" and f"Norm_{s['sample_id']}" in df.columns]
    exp_cols = [f"Norm_{s['sample_id']}" for s in samples if s["condition"] == "exp" and f"Norm_{s['sample_id']}" in df.columns]

    # Panel B: Top 12 Enriched Clones (Receptor / Abortive Trigger candidates)
    top_enr = df[df["log2FC_Norm"] > 0].sort_values(["Reproducible_Enriched", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, False]).head(12).iloc[::-1]
    for i, r in enumerate(top_enr.itertuples(index=False)):
        c_vals = [math.log2(getattr(r, col) + 1.0) for col in ctrl_cols]
        e_vals = [math.log2(getattr(r, col) + 1.0) for col in exp_cols]
        axes[1].scatter(c_vals, [i - 0.14] * len(c_vals), color="#2b6cb0", s=32, alpha=0.85, label="Control" if i == 0 else "")
        axes[1].scatter(e_vals, [i + 0.14] * len(e_vals), color="#c53030", s=32, alpha=0.85, label="Experimental" if i == 0 else "")
        axes[1].plot([np.mean(c_vals), np.mean(e_vals)], [i, i], color="gray", linewidth=1.0, alpha=0.7)
    axes[1].set_yticks(np.arange(len(top_enr)))
    axes[1].set_yticklabels([f"[{r.Site_Class.split('_')[0]}] {r.Display_Label}" for r in top_enr.itertuples(index=False)], fontsize=7.8)
    axes[1].set_xlabel("log2(Normalized Templates + 1)")
    axes[1].set_title("B. Top 12 Enriched Clones (Receptor / Toxicity Trigger)")
    axes[1].legend(frameon=False, fontsize=8, loc="lower right")

    # Panel C: Top 12 Depleted Clones (Sensitizing / Host-Defense / GPL-Barrier Loss)
    top_dep = df[df["log2FC_Norm"] < 0].sort_values(["Reproducible_Depleted", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, True]).head(12).iloc[::-1]
    for i, r in enumerate(top_dep.itertuples(index=False)):
        c_vals = [math.log2(getattr(r, col) + 1.0) for col in ctrl_cols]
        e_vals = [math.log2(getattr(r, col) + 1.0) for col in exp_cols]
        axes[2].scatter(c_vals, [i - 0.14] * len(c_vals), color="#2b6cb0", s=32, alpha=0.85, label="Control" if i == 0 else "")
        axes[2].scatter(e_vals, [i + 0.14] * len(e_vals), color="#805ad5", s=32, alpha=0.85, label="Experimental" if i == 0 else "")
        axes[2].plot([np.mean(c_vals), np.mean(e_vals)], [i, i], color="gray", linewidth=1.0, alpha=0.7)
    axes[2].set_yticks(np.arange(len(top_dep)))
    axes[2].set_yticklabels([f"[{r.Site_Class.split('_')[0]}] {r.Display_Label}" for r in top_dep.itertuples(index=False)], fontsize=7.8)
    axes[2].set_xlabel("log2(Normalized Templates + 1)")
    axes[2].set_title("C. Top 12 Depleted Clones (Sensitizing / Barrier-Defense Loss)")
    axes[2].legend(frameon=False, fontsize=8, loc="lower right")

    fig.suptitle("Two-Tailed Clone-Level Analysis (DESeq2 Median-Ratio Normalized, 3 vs 3 Replicates)", fontsize=13, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_fig(fig, out_dir / "06_site_level_volcano_and_top_clones")


def plot_05_go_dotplot(go_df: pd.DataFrame, out_dir: Path):
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    if go_df.empty:
        ax.text(0.5, 0.5, "No enriched GO terms passed reporting threshold.", ha="center", va="center", fontsize=12)
        ax.axis("off")
        save_fig(fig, out_dir / "05_go_enrichment_dotplot")
        return

    sub = go_df.sort_values(["q_value", "p_value"], ascending=[True, True]).head(20).copy()
    sub["neg_log10_q"] = -np.log10(sub["q_value"].clip(lower=1e-6).fillna(1.0))
    sub["label"] = sub.apply(lambda r: f"[{r['Method']}] {r['GO_ID']} {str(r['Description'])[:48]}", axis=1)
    sub = sub.iloc[::-1]

    y = np.arange(len(sub))
    xvals = sub["Score_or_NES"].fillna(sub["neg_log10_q"]).values
    sizes = np.clip(sub["Gene_Count"].fillna(5).values * 14.0, 30.0, 350.0)
    sc = ax.scatter(xvals, y, s=sizes, c=sub["neg_log10_q"].values, cmap="plasma", edgecolors="black", linewidths=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["label"].tolist(), fontsize=8.5)
    ax.set_xlabel("Enrichment Score / NES (or -log10 q if N/A)")
    ax.set_title("Top Enriched Gene Ontology (GO) Pathways (TRANSIT ONT / FET / GSEA)", fontsize=11, fontweight="bold")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("-log10(Adjusted p-value)")
    fig.tight_layout()
    save_fig(fig, out_dir / "05_go_enrichment_dotplot")


# ---------------------------------------------------------------------------
# Main workflow
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Generate comprehensive TnSeq QC, saturation, receptor & GO summary suite")
    ap.add_argument("--outdir", required=True, help="Pipeline output directory (e.g. results_run1)")
    ap.add_argument("--samples", required=True, help="Path to samples.tsv")
    ap.add_argument("--gene-features", required=True, help="Path to ATCC_19977_gene_features.tsv")
    ap.add_argument("--host-factors", required=True, help="Path to phage_host_factors.tsv")
    ap.add_argument("--ngi-sample-info", default="", help="Optional path to sequencing-core sample_info.txt")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    summary_dir = outdir / "06_summary"
    summary_dir.mkdir(parents=True, exist_ok=True)

    samples = load_samples(Path(args.samples))
    ngi_info = load_ngi_sample_info(Path(args.ngi_sample_info)) if args.ngi_sample_info else {}
    gene_df = pd.read_csv(args.gene_features, sep="\t", dtype=str).fillna("")
    gene_df["start"] = pd.to_numeric(gene_df["start"], errors="coerce").fillna(0).astype(int)
    gene_df["end"] = pd.to_numeric(gene_df["end"], errors="coerce").fillna(0).astype(int)

    hf_df = pd.read_csv(args.host_factors, sep="\t", dtype=str).fillna("")
    hf_by_rs = {}
    for row in hf_df.itertuples(index=False):
        if row.mab_rs_id:
            hf_by_rs[row.mab_rs_id.strip()] = row._asdict()

    # 1. Collect per-sample FastQC, TPP .tn_stats, .wig, and gene saturation
    qc_rows = []
    wig_data = {}
    per_sample_gene_means = {}
    ctrl_coords_ref = None
    ctrl_counts_sum = None

    fastqc_zips = list((outdir / "01_fastqc").glob("*_fastqc.zip"))

    for s in samples:
        sid = s["sample_id"]
        cond = s["condition"]
        wig_path = outdir / "02_tpp" / f"{sid}.wig"
        stats_path = outdir / "02_tpp" / f"{sid}.tn_stats"

        coords, counts = parse_wig_coords_and_counts(wig_path)
        wig_data[sid] = (coords, counts)

        if cond == "ctrl" and len(coords) > 0:
            if ctrl_coords_ref is None:
                ctrl_coords_ref = coords.copy()
                ctrl_counts_sum = counts.copy()
            elif len(coords) == len(ctrl_coords_ref):
                ctrl_counts_sum = ctrl_counts_sum + counts

        tn_stats = parse_tn_stats(stats_path)
        # Match R1 fastqc zip by stem of r1 fastq
        r1_stem = Path(s["r1"]).name.replace(".fastq.gz", "").replace(".fq.gz", "").replace(".fastq", "")
        matched_zip = next((z for z in fastqc_zips if r1_stem and r1_stem in z.name), None)
        fqc = parse_fastqc_zip(matched_zip)

        n_sites = len(counts)
        nz = counts[counts > 0]
        n_nz = len(nz)
        density_pct = (100.0 * n_nz / n_sites) if n_sites else 0.0
        tot_tmpl = float(np.sum(counts)) if n_sites else 0.0
        nz_mean = float(np.mean(nz)) if n_nz else 0.0
        nz_med = float(np.median(nz)) if n_nz else 0.0
        max_rc = float(np.max(counts)) if n_sites else 0.0
        skew, kurt = compute_moments(counts)
        ge1, ge3, ge5, g_means = compute_gene_saturation(coords, counts, gene_df)
        per_sample_gene_means[sid] = g_means

        ngi = ngi_info.get(sid, {})
        qc_rows.append({
            "Sample": sid,
            "Condition": cond,
            "NGI_ID": ngi.get("ngi_id", ""),
            "Raw_Reads_M": ngi.get("mreads", fqc["total_seqs"] / 1e6 if fqc["total_seqs"] else np.nan),
            "Q30_Pct": ngi.get("q30_pct", np.nan),
            "FastQC_GC_Pct": fqc["gc_pct"],
            "Total_Reads_TPP": _to_float(tn_stats.get("total_reads")),
            "Mapped_Reads": _to_float(tn_stats.get("mapped_reads")),
            "Mapped_Pct": _extract_pct(tn_stats.get("mapped_reads")),
            "Primer_Pct": _extract_pct(tn_stats.get("primer_matches")),
            "Vector_Pct": _extract_pct(tn_stats.get("vector_matches")),
            "TA_Sites": n_sites,
            "TA_Sites_Hit": n_nz,
            "TA_Density_Pct": round(density_pct, 2),
            "Genes_ge1_TA_Pct": round(ge1, 2),
            "Genes_ge3_TA_Pct": round(ge3, 2),
            "Genes_ge5_TA_Pct": round(ge5, 2),
            "Total_Templates": round(tot_tmpl, 1),
            "NZMean": round(nz_mean, 2),
            "NZMedian": round(nz_med, 2),
            "Max_Read": round(max_rc, 0),
            "Skewness": round(skew, 2),
            "Kurtosis": round(kurt, 2),
            "High_Skew_Flag": "YES" if (skew > 30.0 or max_rc >= 100000) else "NO",
        })

    # Add POOLED_CTRL row
    if ctrl_coords_ref is not None and ctrl_counts_sum is not None:
        nz = ctrl_counts_sum[ctrl_counts_sum > 0]
        ge1, ge3, ge5, _ = compute_gene_saturation(ctrl_coords_ref, ctrl_counts_sum, gene_df)
        skew, kurt = compute_moments(ctrl_counts_sum)
        qc_rows.append({
            "Sample": "POOLED_CTRL",
            "Condition": "ctrl_pooled",
            "NGI_ID": "B1+C1+D1",
            "Raw_Reads_M": np.nan,
            "Q30_Pct": np.nan,
            "FastQC_GC_Pct": np.nan,
            "Total_Reads_TPP": np.nan,
            "Mapped_Reads": np.nan,
            "Mapped_Pct": np.nan,
            "Primer_Pct": np.nan,
            "Vector_Pct": np.nan,
            "TA_Sites": len(ctrl_counts_sum),
            "TA_Sites_Hit": len(nz),
            "TA_Density_Pct": round(100.0 * len(nz) / len(ctrl_counts_sum), 2),
            "Genes_ge1_TA_Pct": round(ge1, 2),
            "Genes_ge3_TA_Pct": round(ge3, 2),
            "Genes_ge5_TA_Pct": round(ge5, 2),
            "Total_Templates": round(float(np.sum(ctrl_counts_sum)), 1),
            "NZMean": round(float(np.mean(nz)) if len(nz) else 0.0, 2),
            "NZMedian": round(float(np.median(nz)) if len(nz) else 0.0, 2),
            "Max_Read": round(float(np.max(ctrl_counts_sum)), 0),
            "Skewness": round(skew, 2),
            "Kurtosis": round(kurt, 2),
            "High_Skew_Flag": "YES" if (skew > 30.0 or np.max(ctrl_counts_sum) >= 100000) else "NO",
        })
    else:
        ctrl_coords_ref = np.array([], dtype=np.int64)
        ctrl_counts_sum = np.array([], dtype=np.float64)

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(summary_dir / "sequencing_and_saturation_qc.tsv", sep="\t", index=False)

    # 2. Load primary resampling + optional BetaGeom / utest concordance
    high_skew = (outdir / "03_qc" / "high_skew_detected.flag").exists()
    bg_path = outdir / "04_transit" / "resampling_betageom_winz.dat"
    ttr_path = outdir / "04_transit" / "resampling_TTR.dat"
    utest_path = outdir / "04_transit" / "utest_betageom.dat"

    primary_path = bg_path if (high_skew and bg_path.exists()) else ttr_path
    primary_label = "betageom_winz" if primary_path == bg_path else "TTR"
    res_df = parse_transit_resampling(primary_path)

    alt_df = parse_transit_resampling(ttr_path if primary_path == bg_path else bg_path)
    utest_df = parse_transit_resampling(utest_path)

    if not res_df.empty:
        merged = res_df.merge(gene_df, left_on="Orf", right_on="locus_tag", how="left")
        if not alt_df.empty and "Orf" in alt_df.columns and "Adj_p_value" in alt_df.columns:
            alt_sub = alt_df[["Orf", "log2FC", "Adj_p_value"]].rename(
                columns={"log2FC": "Alt_log2FC", "Adj_p_value": "Alt_Adj_p_value"}
            )
            merged = merged.merge(alt_sub, on="Orf", how="left")
        if not utest_df.empty and "Orf" in utest_df.columns and "Adj_p_value" in utest_df.columns:
            u_sub = utest_df[["Orf", "Adj_p_value"]].rename(columns={"Adj_p_value": "Utest_Adj_p_value"})
            merged = merged.merge(u_sub, on="Orf", how="left")

        # Annotate curated host factors & receptor classes
        cur_cat, cur_stage, cur_note, hit_class, disp_lbl = [], [], [], [], []
        for row in merged.itertuples(index=False):
            hf = hf_by_rs.get(row.Orf)
            cat = hf["category"] if hf else ""
            stg = hf["stage"] if hf else ""
            note = hf["mechanism_note"] if hf else ""
            cur_cat.append(cat)
            cur_stage.append(stg)
            cur_note.append(note)

            q = row.Adj_p_value if not pd.isna(row.Adj_p_value) else 1.0
            lfc = row.log2FC if not pd.isna(row.log2FC) else 0.0
            is_surf = (str(getattr(row, "surface_receptor_flag", "NO")) == "YES")

            if q < 0.05 and lfc > 0:
                if hf:
                    hit_class.append("Curated_Host_Factor")
                elif is_surf:
                    hit_class.append("Predicted_Surface_Receptor")
                else:
                    hit_class.append("Predicted_PostEntry_HostFactor")
            elif q < 0.05 and lfc < 0:
                hit_class.append("Depleted_Sensitizing")
            else:
                hit_class.append("NS")

            g_sym = str(getattr(row, "gene", "") or getattr(row, "Name", "") or "").strip()
            leg = str(getattr(row, "legacy_locus_tag", "") or "").strip()
            if g_sym and g_sym != "-" and leg:
                disp_lbl.append(f"{g_sym} ({leg})")
            elif leg:
                disp_lbl.append(leg)
            else:
                disp_lbl.append(row.Orf)

        merged["Curated_Category"] = cur_cat
        merged["Curated_Stage"] = cur_stage
        merged["Curated_Note"] = cur_note
        merged["Hit_Class"] = hit_class
        merged["Display_Label"] = disp_lbl

        # Prioritized predicted receptors & host factors table
        sig_df = merged[merged["Hit_Class"] != "NS"].sort_values(
            ["Hit_Class", "Adj_p_value", "log2FC"], ascending=[True, True, False]
        )
        if sig_df.empty:
            sig_df = merged.sort_values(["Adj_p_value", "log2FC"], ascending=[True, False]).head(30)

        out_cols = [c for c in [
            "Orf", "legacy_locus_tag", "gene", "Hit_Class", "log2FC", "p_value", "Adj_p_value",
            "Mean_Ctrl", "Mean_Exp", "Sites", "Alt_log2FC", "Alt_Adj_p_value", "Utest_Adj_p_value",
            "surface_receptor_flag", "surface_evidence", "Curated_Category", "Curated_Stage",
            "product", "Curated_Note"
        ] if c in sig_df.columns]
        sig_df[out_cols].to_csv(summary_dir / "predicted_receptors_and_host_factors.tsv", sep="\t", index=False)
    else:
        merged = pd.DataFrame()
        sig_df = pd.DataFrame()

    # 2b. Control saturation benchmark vs Rifat et al. 2021 + curated host-factor coverage audit
    bench_df, audit_df = run_control_saturation_and_panel_audit(samples, wig_data, gene_df, hf_df, summary_dir)

    # 2c. Site/clone-level 3-vs-3 replicate enrichment (essential when TA density < 35%)
    site_df = run_site_level_clone_enrichment(samples, wig_data, gene_df, hf_by_rs, summary_dir)

    # 3. Parse TRANSIT GO enrichment outputs
    go_dir = outdir / "05_go_enrichment"
    go_rows = []
    for fname, label in [
        ("go_ontologizer.dat", "ONT"),
        ("go_fet_enriched_pos.dat", "FET_pos"),
        ("go_fet_depleted_neg.dat", "FET_neg"),
        ("go_gsea_slpv.dat", "GSEA"),
    ]:
        go_rows.extend(parse_go_dat(go_dir / fname, label))

    go_df = pd.DataFrame(go_rows)
    if not go_df.empty:
        go_df = go_df.sort_values(["q_value", "p_value"], ascending=[True, True])
    go_df.to_csv(summary_dir / "go_enrichment_summary.tsv", sep="\t", index=False)

    # 4. Generate all 5 figures
    plot_01_sequencing_and_tpp_qc(qc_df, summary_dir)
    plot_02_control_saturation_and_qc(qc_df, wig_data, ctrl_coords_ref, ctrl_counts_sum, summary_dir)
    plot_03_volcano_and_manhattan(merged, summary_dir)
    sample_order = [s["sample_id"] for s in samples]
    plot_04_host_factor_heatmap(merged, per_sample_gene_means, sample_order, summary_dir)
    plot_05_go_dotplot(go_df, summary_dir)
    plot_06_site_level_clones(site_df, samples, summary_dir)

    # 5. Write Executive Markdown Report
    report_path = summary_dir / "summary_report.md"
    ctrl_list_str = ", ".join(f"`{s['sample_id']}`" for s in samples if s["condition"] == "ctrl")
    exp_list_str = ", ".join(f"`{s['sample_id']}`" for s in samples if s["condition"] == "exp")
    lines = [
        "# TnSeq Phage Challenge Summary Report",
        "",
        f"- **Primary TRANSIT Resampling Model:** `{primary_label}` (`high_skew_detected.flag` = `{high_skew}`)",
        f"- **Controls (`ctrl`):** {ctrl_list_str}",
        f"- **Experimental (`exp`):** {exp_list_str}",
        "",
        "---",
        "",
        "## 1. Raw Sequencing & TPP Preprocessing QC",
        "",
        "![Raw Sequencing & TPP QC](01_sequencing_and_tpp_qc.png)",
        "",
        "| Sample | Cond | Raw Reads (M) | >=Q30 (%) | Mapped (%) | Unique Templates | TA Density (%) | Genes >=1 TA (%) | NZMean | Skewness | High Skew? |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in qc_df.itertuples(index=False):
        rm = f"{r.Raw_Reads_M:.2f}" if not pd.isna(r.Raw_Reads_M) else "-"
        q30 = f"{r.Q30_Pct:.2f}" if not pd.isna(r.Q30_Pct) else "-"
        mp = f"{r.Mapped_Pct:.1f}" if not pd.isna(r.Mapped_Pct) else "-"
        lines.append(
            f"| `{r.Sample}` | `{r.Condition}` | {rm} | {q30} | {mp} | {int(r.Total_Templates):,} | "
            f"{r.TA_Density_Pct:.2f}% | {r.Genes_ge1_TA_Pct:.1f}% | {r.NZMean:.1f} | {r.Skewness:.1f} | {r.High_Skew_Flag} |"
        )

    lines += [
        "",
        "> Full per-sample metrics saved to `sequencing_and_saturation_qc.tsv`.",
        "",
        "---",
        "",
        "## 2. Control Library Saturation & Skew/Jackpotting Diagnostics",
        "",
        "![Control Saturation and QC](02_control_saturation_and_qc.png)",
        "",
    ]
    pooled = qc_df[qc_df["Sample"] == "POOLED_CTRL"]
    if not pooled.empty:
        p = pooled.iloc[0]
        sat_verdict = (
            "SATURATED (comparable to Rifat et al. 2021)"
            if p["TA_Density_Pct"] >= 60.0
            else (
                "MODERATELY SATURATED (meets TRANSIT >=35% guideline, below Rifat et al. 85.7%)"
                if p["TA_Density_Pct"] >= 35.0
                else "BOTTLENECKED / LOW SATURATION (below TRANSIT 35% guideline & Rifat et al. 85.7%; rely on clone-level analysis below)"
            )
        )
        lines += [
            f"- **Pooled Controls (`TnSeq_B1 + C1 + D1`):** **{p['TA_Density_Pct']:.2f}%** of genomic TA sites hit "
            f"({int(p['TA_Sites_Hit']):,} / {int(p['TA_Sites']):,}), covering **{p['Genes_ge1_TA_Pct']:.1f}%** of CDS with ≥1 TA hit "
            f"(**{p['Genes_ge3_TA_Pct']:.1f}%** with ≥3 TAs, **{p['Genes_ge5_TA_Pct']:.1f}%** with ≥5 TAs; NZMean = {p['NZMean']:.1f}).",
            f"- **Benchmark vs. Rifat et al. (2021, *mBio*, ATCC 19977 = 85.7% TA saturation):** `{sat_verdict}`",
            "",
        ]

    if not bench_df.empty:
        lines += [
            "### Control Replicate Rarefaction Curve",
            "",
            "| Control Pool | Cum. TAs Hit | New TAs Added | TA Saturation (%) | Genes >=1 TA (%) | Genes >=3 TAs (%) | Ref (Rifat 2021) |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
        for b in bench_df.itertuples(index=False):
            lines.append(
                f"| `{b.Stage}` | {int(b.Cumulative_TAs_Hit):,} / {int(b.Total_TA_Sites):,} | +{int(b.New_TAs_Added):,} | "
                f"{b.TA_Saturation_Pct:.2f}% | {b.Genes_ge1_TA_Pct:.1f}% | {b.Genes_ge3_TA_Pct:.1f}% | 85.7% |"
            )
        lines.append("")

    if not audit_df.empty:
        n_rep = int((audit_df["Ctrl_TAs_Hit"] > 0).sum())
        lines += [
            f"### Curated Host-Factor Library Coverage Audit ({n_rep} / {len(audit_df)} genes represented in controls)",
            "",
            "| Gene | MAB ID | Category | Mabs Ess. | Gene TAs | Ctrl TAs Hit | Pooled Ctrl Templates | Library Status |",
            "| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :--- |",
        ]
        for a in audit_df.itertuples(index=False):
            lines.append(
                f"| `{a.Gene}` | `{a.MAB_ID}` | `{a.Category}` | {a.Mabs_Essentiality} | "
                f"{int(a.Total_Gene_TAs)} | {int(a.Ctrl_TAs_Hit)} | {a.Ctrl_Pooled_Templates:.0f} | `{a.Library_Status}` |"
            )
        lines.append("")

    lines += [
        "",
        "---",
        "",
        "## 2B. Site/Clone-Level 3-vs-3 Replicate Enrichment (Bottleneck-Resilient Rescue)",
        "",
        "![Site/Clone-Level Enrichment](06_site_level_volcano_and_top_clones.png)",
        "",
    ]
    if not site_df.empty:
        n_repro_pos = int(site_df["Reproducible_Enriched"].sum())
        n_repro_neg = int(site_df["Reproducible_Depleted"].sum())
        lines += [
            f"- **Represented clones analyzed (≥10 pooled templates, DESeq2 median-of-ratios normalized):** **{len(site_df):,}** TA sites.",
            f"- **Reproducibly Enriched Clones (`log2FC >= 1`, all Exp > max Ctrl, Welch `p < 0.05` — candidate receptors / abortive-infection triggers):** **{n_repro_pos}**",
            f"- **Reproducibly Depleted Clones (`log2FC <= -1`, all Exp < min Ctrl, Welch `p < 0.05` — candidate host-defense / barrier loss sensitizing WT to phage):** **{n_repro_neg}**",
            "",
            "### Top 15 Enriched Individual TA Clones (Adsorption Receptor / Abortive Trigger Candidates)",
            "",
            "| TA Coord | Locus (`MAB_RS` / `MAB`) | Gene | ORF% | Class | Ctrl Norm | Exp Norm | log2FC | Welch p | 3/3 > CtrlMax | Product |",
            "| :---: | :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
        ]
        top_pos = site_df[site_df["log2FC_Norm"] > 0].sort_values(
            ["Reproducible_Enriched", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, False]
        ).head(15)
        for r in top_pos.itertuples(index=False):
            op = f"{r.ORF_Pos_Pct:.0f}%" if not pd.isna(r.ORF_Pos_Pct) else "IG"
            lines.append(
                f"| `{int(r.TA_Coord)}` | `{r.Orf}` / `{r.Legacy_Locus_Tag}` | `{r.Gene or '-'}` | {op} | "
                f"`{r.Site_Class}` | {r.Ctrl_Norm_Mean:.1f} | {r.Exp_Norm_Mean:.1f} | {r.log2FC_Norm:.2f} | "
                f"{r.Welch_p_value:.2e} | {int(r.Exp_Reps_gt_CtrlMax)}/3 | {str(r.Product)[:48]} |"
            )

        lines += [
            "",
            "### Top 15 Depleted Individual TA Clones (Sensitizing / Host-Defense / Barrier-Loss Candidates)",
            "",
            "| TA Coord | Locus (`MAB_RS` / `MAB`) | Gene | ORF% | Class | Ctrl Norm | Exp Norm | log2FC | Welch p | 3/3 < CtrlMin | Product |",
            "| :---: | :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
        ]
        top_neg = site_df[site_df["log2FC_Norm"] < 0].sort_values(
            ["Reproducible_Depleted", "Welch_p_value", "log2FC_Norm"], ascending=[False, True, True]
        ).head(15)
        for r in top_neg.itertuples(index=False):
            op = f"{r.ORF_Pos_Pct:.0f}%" if not pd.isna(r.ORF_Pos_Pct) else "IG"
            lines.append(
                f"| `{int(r.TA_Coord)}` | `{r.Orf}` / `{r.Legacy_Locus_Tag}` | `{r.Gene or '-'}` | {op} | "
                f"`{r.Site_Class}` | {r.Ctrl_Norm_Mean:.1f} | {r.Exp_Norm_Mean:.1f} | {r.log2FC_Norm:.2f} | "
                f"{r.Welch_p_value:.2e} | {int(r.Exp_Reps_lt_CtrlMin)}/3 | {str(r.Product)[:48]} |"
            )
        lines += ["", "> Full two-tailed clone-level table saved to `site_level_clone_enrichment.tsv`.", ""]

    lines += [
        "",
        "---",
        "",
        "## 3. Predicted Phage Receptors & Host Factors",
        "",
        "![Volcano and Manhattan](03_volcano_and_manhattan.png)",
        "",
        "![Host Factor Heatmap](04_host_factor_heatmap.png)",
        "",
    ]

    if not merged.empty:
        n_cur = int((merged["Hit_Class"] == "Curated_Host_Factor").sum())
        n_surf = int((merged["Hit_Class"] == "Predicted_Surface_Receptor").sum())
        n_post = int((merged["Hit_Class"] == "Predicted_PostEntry_HostFactor").sum())
        n_dep = int((merged["Hit_Class"] == "Depleted_Sensitizing").sum())
        lines += [
            f"- **Significant Hits (`q < 0.05`):** **{n_cur}** curated host-factor matches, **{n_surf}** *de novo* predicted surface/envelope receptor candidates, **{n_post}** predicted post-entry host factors, and **{n_dep}** depleted (phage-sensitizing) genes.",
            "",
            "### Top 20 Enriched Host-Factor & Predicted Receptor Hits",
            "",
            "| Locus (`MAB_RS` / `MAB`) | Gene | Class | log2FC | Adj p-val | Mean Ctrl | Mean Exp | Product / Surface Evidence |",
            "| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :--- |",
        ]
        top20 = merged[(merged["log2FC"] > 0)].sort_values(["Adj_p_value", "log2FC"], ascending=[True, False]).head(20)
        for r in top20.itertuples(index=False):
            ev = r.Curated_Stage if r.Curated_Stage else r.surface_evidence
            prod = str(r.product)[:55]
            extra = f" [{ev}]" if ev else ""
            lines.append(
                f"| `{r.Orf}` / `{r.legacy_locus_tag}` | `{r.gene or '-'}` | `{r.Hit_Class}` | "
                f"{r.log2FC:.2f} | {r.Adj_p_value:.2e} | {r.Mean_Ctrl:.1f} | {r.Mean_Exp:.1f} | {prod}{extra} |"
            )

    lines += [
        "",
        "> Full prioritized table saved to `predicted_receptors_and_host_factors.tsv`.",
        "",
        "---",
        "",
        "## 4. TRANSIT Gene Ontology (GO) Pathway Enrichment",
        "",
        "![GO Enrichment Dotplot](05_go_enrichment_dotplot.png)",
        "",
    ]
    if not go_df.empty:
        sig_go = go_df[go_df["q_value"] < 0.1].head(15)
        if sig_go.empty:
            sig_go = go_df.head(10)
        lines += [
            "| Method | GO ID | Description | Genes | Score / NES | p-val | Adj p-val |",
            "| :--- | :--- | :--- | :---: | :---: | :---: | :---: |",
        ]
        for r in sig_go.itertuples(index=False):
            sc_s = f"{r.Score_or_NES:.2f}" if not pd.isna(r.Score_or_NES) else "-"
            pv_s = f"{r.p_value:.2e}" if not pd.isna(r.p_value) else "-"
            qv_s = f"{r.q_value:.2e}" if not pd.isna(r.q_value) else "-"
            lines.append(
                f"| `{r.Method}` | `{r.GO_ID}` | {str(r.Description)[:60]} | {r.Gene_Count} | {sc_s} | {pv_s} | {qv_s} |"
            )
    else:
        lines.append("_No GO enrichment results found in `05_go_enrichment/`._")

    lines.append("")
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"[OK] Summary suite written to {summary_dir}")


if __name__ == "__main__":
    main()
