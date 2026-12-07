#!/usr/bin/env python3
"""
TnSeq QC & Mycobacteriophage Host-Factor Annotation Utility.

Subcommands:
  qc        Compute .wig & .tn_stats QC metrics, flag dominant-mutant skew
            (recommending BetaGeom / winsorization / utest when skew > 30).
  annotate  Annotate TRANSIT resampling output with curated mycobacteriophage
            host factors, cross-species essentiality, optional ortholog/pathway
            maps, and single-gene pathway outlier flags (e.g. mshC vs mshA).
"""

import argparse
import csv
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def parse_wig(wig_path: Path):
    """Parse a TRANSIT .wig file and return list of numeric counts."""
    counts = []
    with wig_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("variableStep") or line.startswith("fixedStep") or line.startswith("track"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                try:
                    counts.append(float(parts[1]))
                except ValueError:
                    continue
    return counts


def compute_moments(values):
    """Compute sample skewness and excess kurtosis (Fisher) on non-zero or all values."""
    n = len(values)
    if n < 3:
        return 0.0, 0.0
    mean = sum(values) / n
    m2 = sum((x - mean) ** 2 for x in values) / n
    if m2 == 0:
        return 0.0, 0.0
    m3 = sum((x - mean) ** 3 for x in values) / n
    m4 = sum((x - mean) ** 4 for x in values) / n
    skew = m3 / (m2 ** 1.5)
    kurt = (m4 / (m2 ** 2)) - 3.0
    return skew, kurt


def parse_tn_stats(stats_path: Path):
    """Parse a TPP .tn_stats file into a key-value dict."""
    metrics = {}
    if not stats_path or not stats_path.exists():
        return metrics
    with stats_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or not line.startswith("#"):
                continue
            # Typical TPP format: "# mapped_reads: 4123456 (82.1%)"
            m = re.match(r"^#\s*([A-Za-z0-9_]+)\s*[:=]\s*(.+)$", line)
            if m:
                key, val = m.group(1).strip(), m.group(2).strip()
                metrics[key] = val
    return metrics


def extract_first_number(text: str):
    if text is None:
        return None
    m = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", str(text))
    return float(m.group(0)) if m else None


def extract_percent(text: str):
    if text is None:
        return None
    m = re.search(r"\(([-+]?\d*\.?\d+)%\)", str(text))
    return float(m.group(1)) if m else None


def cmd_qc(args):
    wig_files = [Path(p) for p in args.wigs]
    out_tsv = Path(args.output)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    any_high_skew = False

    for wig in wig_files:
        counts = parse_wig(wig)
        n_sites = len(counts)
        nz = [c for c in counts if c > 0]
        n_nz = len(nz)
        density = (n_nz / n_sites) if n_sites else 0.0
        total_reads = sum(counts)
        mean_all = (total_reads / n_sites) if n_sites else 0.0
        nz_mean = (sum(nz) / n_nz) if n_nz else 0.0
        nz_median = statistics.median(nz) if n_nz else 0.0
        max_read = max(counts) if counts else 0.0
        skew_all, kurt_all = compute_moments(counts)

        # Look for matching .tn_stats file
        stats_candidates = [
            wig.with_suffix(".tn_stats"),
            wig.parent / f"{wig.stem}.tn_stats",
        ]
        stats_file = next((c for c in stats_candidates if c.exists()), None)
        tn_stats = parse_tn_stats(stats_file)

        primer_pct = extract_percent(tn_stats.get("primer_matches"))
        vector_pct = extract_percent(tn_stats.get("vector_matches"))
        mapped_pct = extract_percent(tn_stats.get("mapped_reads"))

        flags = []
        if density < args.min_density:
            flags.append(f"LOW_DENSITY(<{args.min_density:.2f})")
        if nz_mean < args.min_nzmean:
            flags.append(f"LOW_NZMEAN(<{args.min_nzmean:g})")
        if total_reads < args.min_reads:
            flags.append(f"LOW_READS(<{int(args.min_reads)})")
        if skew_all > args.max_skew or max_read >= args.jackpot_threshold:
            flags.append("HIGH_SKEW_DOMINANT_MUTANT")
            any_high_skew = True
        if primer_pct is not None and primer_pct > 10.0:
            flags.append(f"HIGH_PRIMER_DIMER({primer_pct:.1f}%)")
        if vector_pct is not None and vector_pct > 5.0:
            flags.append(f"HIGH_VECTOR_CONTAM({vector_pct:.1f}%)")

        rec_norm = "betageom+winz+utest" if "HIGH_SKEW_DOMINANT_MUTANT" in flags else "TTR"

        rows.append({
            "Sample": wig.name,
            "TA_Sites": n_sites,
            "Sites_Hit": n_nz,
            "Density": f"{density:.4f}",
            "Mean_Read": f"{mean_all:.2f}",
            "NZMean_Read": f"{nz_mean:.2f}",
            "NZMedian_Read": f"{nz_median:.2f}",
            "Max_Read": f"{max_read:.0f}",
            "Total_Reads": f"{total_reads:.0f}",
            "Skewness": f"{skew_all:.2f}",
            "Kurtosis": f"{kurt_all:.2f}",
            "Mapped_Pct": f"{mapped_pct:.1f}" if mapped_pct is not None else "",
            "Primer_Pct": f"{primer_pct:.1f}" if primer_pct is not None else "",
            "Vector_Pct": f"{vector_pct:.1f}" if vector_pct is not None else "",
            "Recommended_Norm": rec_norm,
            "QC_Flags": ";".join(flags) if flags else "PASS",
        })

    fieldnames = list(rows[0].keys()) if rows else []
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    flag_file = out_tsv.parent / "high_skew_detected.flag"
    if any_high_skew:
        flag_file.write_text("HIGH_SKEW_DOMINANT_MUTANT detected; recommend betageom + -winz + utest\n", encoding="utf-8")
    elif flag_file.exists():
        flag_file.unlink()

    print(f"[QC] Wrote {out_tsv} ({len(rows)} samples). High skew detected: {any_high_skew}")


def load_phage_factors(tsv_path: Path):
    """Load phage_host_factors.tsv indexed by lowercase gene name and locus IDs."""
    by_key = {}
    if not tsv_path or not tsv_path.exists():
        return by_key
    with tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            for col in ("gene_name", "mab_id", "mab_rs_id", "msmeg_id", "rv_id"):
                val = (row.get(col) or "").strip()
                if val:
                    by_key[val.lower()] = row
    return by_key


def load_ortholog_map(tsv_path: Path):
    """Load optional user-supplied ortholog/essentiality TSV keyed by first column (ORF)."""
    by_orf = {}
    if not tsv_path or not tsv_path.exists():
        return by_orf
    with tsv_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return by_orf
        key_col = reader.fieldnames[0]
        for row in reader:
            k = (row.get(key_col) or "").strip().lower()
            if k:
                by_orf[k] = row
    return by_orf


def load_pathway_map(path: Path):
    """Load gene-to-pathway TSV (col 0 = ORF/gene, col 1 = pathway/GO ID)."""
    gene_to_pathways = defaultdict(set)
    pathway_to_genes = defaultdict(set)
    if not path or not path.exists():
        return gene_to_pathways, pathway_to_genes
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            gene = parts[0].strip().lower()
            pw = parts[1].strip()
            if gene and pw:
                gene_to_pathways[gene].add(pw)
                pathway_to_genes[pw].add(gene)
    return gene_to_pathways, pathway_to_genes


def parse_transit_table(path: Path):
    """Parse a TRANSIT resampling or utest output file."""
    header = None
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                # TRANSIT writes the column header as the last comment line starting with #Orf
                if stripped.lower().startswith("#orf"):
                    header = [h.strip() for h in stripped.lstrip("#").split("\t")]
                continue
            parts = stripped.split("\t")
            if header is None:
                # Fallback if header wasn't commented
                if parts[0].lower() == "orf":
                    header = [h.strip() for h in parts]
                    continue
                else:
                    raise ValueError(f"Could not locate header in TRANSIT file: {path}")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))
            row = dict(zip(header, parts[:len(header)]))
            rows.append(row)
    return header, rows


def infer_operon_prefix(gene_name: str):
    """Infer a 3-letter gene family/operon prefix (e.g. mshC -> msh) for fallback outlier check."""
    if not gene_name or gene_name in ("-", ""):
        return None
    m = re.match(r"^([a-z]{3})[A-Z0-9]$", gene_name.strip())
    return m.group(1) if m else None


def safe_float(val, default=float("nan")):
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def cmd_annotate(args):
    resampling_path = Path(args.resampling)
    out_tsv = Path(args.output)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    factors = load_phage_factors(Path(args.host_factors)) if args.host_factors else {}
    orthologs = load_ortholog_map(Path(args.ortholog_map)) if args.ortholog_map else {}
    gene_to_pw, pw_to_genes = load_pathway_map(Path(args.pathway_map)) if args.pathway_map else (defaultdict(set), defaultdict(set))

    # Optional secondary TRANSIT outputs (e.g. betageom resampling or utest) for cross-check
    alt_hits = {}
    if args.alt_resampling and Path(args.alt_resampling).exists():
        _, alt_rows = parse_transit_table(Path(args.alt_resampling))
        for r in alt_rows:
            orf = (r.get("Orf") or "").strip().lower()
            if orf:
                alt_hits[orf] = {
                    "Alt_log2FC": r.get("log2FC", ""),
                    "Alt_Adj_pval": r.get("Adj. p-val", r.get("q-value", "")),
                }

    header, rows = parse_transit_table(resampling_path)

    # Identify significant genes first (for single-gene pathway outlier detection)
    sig_orfs = set()
    operon_members = defaultdict(set)
    for r in rows:
        orf = (r.get("Orf") or "").strip().lower()
        name = (r.get("Name") or "").strip()
        lfc = safe_float(r.get("log2FC"))
        padj = safe_float(r.get("Adj. p-val", r.get("q-value")))
        if not math.isnan(padj) and not math.isnan(lfc):
            if padj < args.padj and abs(lfc) >= args.lfc:
                sig_orfs.add(orf)
        prefix = infer_operon_prefix(name)
        if prefix:
            operon_members[prefix].add(orf)

    annotated = []
    known_hits_summary = []
    novel_hits_summary = []
    outlier_hits_summary = []

    for r in rows:
        orf_raw = (r.get("Orf") or "").strip()
        name_raw = (r.get("Name") or "").strip()
        orf_l = orf_raw.lower()
        name_l = name_raw.lower()
        lfc = safe_float(r.get("log2FC"))
        padj = safe_float(r.get("Adj. p-val", r.get("q-value")))
        is_sig = (orf_l in sig_orfs)

        # Match curated phage host factor
        hit_factor = factors.get(orf_l) or factors.get(name_l)
        cat = hit_factor["category"] if hit_factor else ""
        stage = hit_factor["stage"] if hit_factor else ""
        ess_str = ""
        if hit_factor:
            ess_parts = []
            for sp, col in (("Msmeg", "msmeg_essentiality"), ("Mtb", "mtb_essentiality"), ("Mabs", "mabs_essentiality")):
                v = (hit_factor.get(col) or "").strip()
                if v:
                    ess_parts.append(f"{sp}:{v}")
            ess_str = "; ".join(ess_parts)
        note = hit_factor["mechanism_note"] if hit_factor else ""

        # Optional ortholog / legacy locus tag lookup
        orth = orthologs.get(orf_l) or orthologs.get(name_l)
        legacy_tag = ""
        orth_str = ""
        if orth:
            legacy_tag = (orth.get("old_locus_tag") or "").strip()
            orth_str = "; ".join(f"{k}={v}" for k, v in orth.items() if v and k.lower() not in ("orf", "old_locus_tag"))
        if not hit_factor and legacy_tag:
            hit_factor = factors.get(legacy_tag.lower())
            if hit_factor:
                cat = hit_factor["category"]
                stage = hit_factor["stage"]
                ess_parts = []
                for sp, col in (("Msmeg", "msmeg_essentiality"), ("Mtb", "mtb_essentiality"), ("Mabs", "mabs_essentiality")):
                    v = (hit_factor.get(col) or "").strip()
                    if v:
                        ess_parts.append(f"{sp}:{v}")
                ess_str = "; ".join(ess_parts)
                note = hit_factor["mechanism_note"]

        # Single-gene pathway outlier check
        outlier_flag = ""
        if is_sig:
            pws = gene_to_pw.get(orf_l) or gene_to_pw.get(name_l)
            if pws:
                isolated_pws = []
                for pw in sorted(pws):
                    members = pw_to_genes[pw]
                    if len(members) >= 3:
                        n_sig_in_pw = sum(1 for m in members if m in sig_orfs)
                        if n_sig_in_pw == 1 or (n_sig_in_pw / len(members)) < 0.25:
                            isolated_pws.append(f"{pw}({n_sig_in_pw}/{len(members)})")
                if isolated_pws:
                    outlier_flag = "SINGLE_GENE_PATHWAY_OUTLIER:" + ",".join(isolated_pws[:3])
            else:
                prefix = infer_operon_prefix(name_raw)
                if prefix and len(operon_members[prefix]) >= 3:
                    members = operon_members[prefix]
                    n_sig_in_op = sum(1 for m in members if m in sig_orfs)
                    if n_sig_in_op == 1:
                        outlier_flag = f"SINGLE_GENE_FAMILY_OUTLIER:{prefix}*({n_sig_in_op}/{len(members)})"

        out_row = dict(r)
        out_row["Legacy_Locus_Tag"] = legacy_tag
        out_row["Significant"] = "YES" if is_sig else "NO"
        out_row["PhageFactor_Category"] = cat
        out_row["PhageFactor_Stage"] = stage
        out_row["CrossSpecies_Essentiality"] = ess_str
        out_row["Ortholog_Info"] = orth_str
        out_row["SingleGene_Outlier_Flag"] = outlier_flag
        out_row["PhageFactor_Note"] = note
        if alt_hits:
            alt = alt_hits.get(orf_l, {})
            out_row["Alt_log2FC"] = alt.get("Alt_log2FC", "")
            out_row["Alt_Adj_pval"] = alt.get("Alt_Adj_pval", "")
        annotated.append(out_row)

        if is_sig:
            orf_disp = f"{orf_raw} ({legacy_tag})" if legacy_tag else orf_raw
            item = (padj, -abs(lfc), orf_disp, name_raw, lfc, padj, cat, stage, ess_str, outlier_flag, r.get("Desc", ""))
            if cat:
                known_hits_summary.append(item)
            else:
                novel_hits_summary.append(item)
            if outlier_flag:
                outlier_hits_summary.append(item)

    out_fields = list(annotated[0].keys()) if annotated else header
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(annotated)

    # Generate concise Markdown QC & Hit Summary Report
    report_path = Path(args.report) if args.report else out_tsv.with_name("pipeline_qc_report.md")
    lines = [
        "# TnSeq QC & Mycobacteriophage Host-Factor Report",
        "",
        f"- **TRANSIT input:** `{resampling_path.name}`",
        f"- **Significance thresholds:** `Adj. p-val < {args.padj}`, `|log2FC| >= {args.lfc}`",
        f"- **Total significant genes:** {len(sig_orfs)} (Known phage factors: {len(known_hits_summary)}, Unannotated/novel: {len(novel_hits_summary)}, Single-gene pathway outliers: {len(outlier_hits_summary)})",
        "",
    ]

    if args.qc_summary and Path(args.qc_summary).exists():
        lines.append("## 1. Sample QC Summary")
        lines.append("")
        with Path(args.qc_summary).open("r", encoding="utf-8") as qfh:
            qrows = list(csv.DictReader(qfh, delimiter="\t"))
        if qrows:
            cols = ["Sample", "Density", "NZMean_Read", "Max_Read", "Total_Reads", "Skewness", "Recommended_Norm", "QC_Flags"]
            lines.append("| " + " | ".join(cols) + " |")
            lines.append("| " + " | ".join(["---"] * len(cols)) + " |")
            for qr in qrows:
                lines.append("| " + " | ".join(qr.get(c, "") for c in cols) + " |")
            lines.append("")

    lines.append("## 2. Significant Known Mycobacteriophage Host Factors")
    lines.append("")
    if known_hits_summary:
        known_hits_summary.sort()
        lines.append("| ORF | Gene | log2FC | Adj. p-val | Category | Stage | Cross-Species Essentiality |")
        lines.append("| --- | --- | --- | --- | --- | --- | --- |")
        for _, _, orf, name, lfc, padj, cat, stage, ess, _, _ in known_hits_summary[:30]:
            lines.append(f"| {orf} | {name} | {lfc:.2f} | {padj:.3g} | {cat} | {stage} | {ess} |")
    else:
        lines.append("_None passed significance thresholds._")
    lines.append("")

    lines.append("## 3. Single-Gene Pathway / Operon Outliers (Potential Moonlighting Hits)")
    lines.append("")
    if outlier_hits_summary:
        outlier_hits_summary.sort()
        lines.append("| ORF | Gene | log2FC | Adj. p-val | Outlier Flag | Description |")
        lines.append("| --- | --- | --- | --- | --- | --- |")
        for _, _, orf, name, lfc, padj, _, _, _, oflag, desc in outlier_hits_summary[:30]:
            lines.append(f"| {orf} | {name} | {lfc:.2f} | {padj:.3g} | {oflag} | {desc} |")
    else:
        lines.append("_No single-gene pathway/operon outliers flagged._")
    lines.append("")

    lines.append("## 4. Top Unannotated / Novel Significant Hits (Top 25 by Adj. p-val)")
    lines.append("")
    if novel_hits_summary:
        novel_hits_summary.sort()
        lines.append("| ORF | Gene | log2FC | Adj. p-val | Description |")
        lines.append("| --- | --- | --- | --- | --- |")
        for _, _, orf, name, lfc, padj, _, _, _, _, desc in novel_hits_summary[:25]:
            lines.append(f"| {orf} | {name} | {lfc:.2f} | {padj:.3g} | {desc} |")
    else:
        lines.append("_None passed significance thresholds._")
    lines.append("")

    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"[ANNOTATE] Wrote {out_tsv} and {report_path}")


def main():
    parser = argparse.ArgumentParser(description="TnSeq QC and Mycobacteriophage Host-Factor Annotation")
    sub = parser.add_subparsers(dest="cmd")
    sub.required = True

    p_qc = sub.add_parser("qc", help="Compute .wig and .tn_stats QC metrics and flag high skew")
    p_qc.add_argument("--wigs", nargs="+", required=True, help="One or more .wig files")
    p_qc.add_argument("-o", "--output", required=True, help="Output qc_summary.tsv")
    p_qc.add_argument("--min-density", type=float, default=0.30, help="Minimum TA insertion density (default: 0.30)")
    p_qc.add_argument("--min-nzmean", type=float, default=10.0, help="Minimum NZMean read count (default: 10)")
    p_qc.add_argument("--min-reads", type=float, default=1_000_000, help="Minimum total reads (default: 1,000,000)")
    p_qc.add_argument("--max-skew", type=float, default=30.0, help="Skewness threshold to flag dominant-mutant skew (default: 30)")
    p_qc.add_argument("--jackpot-threshold", type=float, default=100_000, help="MaxReadCount threshold for jackpotting warning (default: 100,000)")
    p_qc.set_defaults(func=cmd_qc)

    p_ann = sub.add_parser("annotate", help="Annotate TRANSIT resampling output")
    p_ann.add_argument("--resampling", required=True, help="TRANSIT resampling output file")
    p_ann.add_argument("-o", "--output", required=True, help="Output annotated_resampling.tsv")
    p_ann.add_argument("--report", help="Output markdown report path (default: pipeline_qc_report.md next to output)")
    p_ann.add_argument("--qc-summary", help="Optional qc_summary.tsv from the qc subcommand")
    p_ann.add_argument("--host-factors", default=str(Path(__file__).with_name("phage_host_factors.tsv")), help="Path to phage_host_factors.tsv")
    p_ann.add_argument("--ortholog-map", help="Optional TSV mapping ORF -> orthologs/essentiality")
    p_ann.add_argument("--pathway-map", help="Optional TSV mapping ORF -> Pathway/GO term for single-gene outlier detection")
    p_ann.add_argument("--alt-resampling", help="Optional secondary TRANSIT output (e.g. betageom/utest) to merge for comparison")
    p_ann.add_argument("--padj", type=float, default=0.05, help="Adjusted p-value cutoff (default: 0.05)")
    p_ann.add_argument("--lfc", type=float, default=1.0, help="Absolute log2FC cutoff (default: 1.0)")
    p_ann.set_defaults(func=cmd_annotate)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
