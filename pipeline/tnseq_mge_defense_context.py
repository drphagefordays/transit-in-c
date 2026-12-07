#!/usr/bin/env python3
"""
tnseq_mge_defense_context.py — relate clone-level TnSeq hits to MGE predictions (geNomad) and anti-phage
defense systems (DefenseFinder), strand-aware (upstream/downstream of each system), with optional phold
functional annotation of otherwise "unannotated" genes.

All region-level p-values are EXPLORATORY: families are defined post hoc from genome annotations, and the
underlying clone-level tests are weak (n=3 vs 3). Region-restricted BH/Bonferroni is reported alongside the
genome-wide BH q so the reader can see both.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

UNANNOT = re.compile(r"hypothetical|DUF\d+|uncharacteri[sz]ed|domain-containing protein$|family protein$", re.I)


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    r = p[o] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(r, 0, 1)
    return out


def is_unannot(prod, phold_func=None):
    prod = str(prod)
    if phold_func is not None and phold_func not in ("", "unknown function", "nan", None):
        return False
    return bool(UNANNOT.search(prod)) or prod in ("", "intergenic", "nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clones", required=True)
    ap.add_argument("--gene-features", required=True)
    ap.add_argument("--provirus-tsv", required=True)
    ap.add_argument("--defense-systems", required=True)
    ap.add_argument("--phold-tsv", default="")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--windows-kb", default="10,25")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    cl = pd.read_csv(a.clones, sep="\t")
    gf = pd.read_csv(a.gene_features, sep="\t", dtype=str).fillna("")
    gf["start"] = gf["start"].astype(int)
    gf["end"] = gf["end"].astype(int)
    gmap = gf.set_index("locus_tag")

    # optional phold function per locus
    phold = {}
    if a.phold_tsv and Path(a.phold_tsv).exists():
        pdf = pd.read_csv(a.phold_tsv, sep="\t", dtype=str).fillna("")
        idcol = "cds_id" if "cds_id" in pdf.columns else pdf.columns[0]
        fcol = "function" if "function" in pdf.columns else None
        pcol = "product" if "product" in pdf.columns else None
        for r in pdf.itertuples(index=False):
            d = r._asdict()
            phold[d[idcol]] = (d.get(fcol, "") if fcol else "", d.get(pcol, "") if pcol else "")
    cl["Phold_Function"] = cl["Orf"].map(lambda x: phold.get(x, ("", ""))[0])
    cl["Phold_Product"] = cl["Orf"].map(lambda x: phold.get(x, ("", ""))[1])
    cl["Unannotated"] = [is_unannot(p, f if phold else None) for p, f in zip(cl["Product"].astype(str), cl["Phold_Function"])]

    # genome-wide family
    cl["BH_q_genome"] = bh(cl["Welch_p_value"].fillna(1).values)
    print(f"[info] clones={len(cl)}  nominal p<0.05={int((cl.Welch_p_value<0.05).sum())}  "
          f"(expected by chance ~{0.05*len(cl):.0f})  min genome-wide BH q={cl.BH_q_genome.min():.3f}")

    # --- MGE regions
    pv = pd.read_csv(a.provirus_tsv, sep="\t")
    mge = [(r.seq_name.split("|")[-1], int(r.start), int(r.end)) for r in pv.itertuples(index=False)]
    cl["MGE"] = ""
    for name, s, e in mge:
        cl.loc[(cl.TA_Coord >= s) & (cl.TA_Coord <= e), "MGE"] = name
    rows = []
    bg = cl[cl.MGE == ""]
    for name, s, e in mge:
        r = cl[cl.MGE == name]
        if len(r) == 0:
            continue
        mw = stats.mannwhitneyu(r.log2FC_Norm, bg.log2FC_Norm, alternative="two-sided").pvalue
        ks = stats.ks_2samp(r.Welch_p_value, bg.Welch_p_value).pvalue
        fish = stats.fisher_exact([[int((r.Welch_p_value < 0.05).sum()), int((r.Welch_p_value >= 0.05).sum())],
                                   [int((bg.Welch_p_value < 0.05).sum()), int((bg.Welch_p_value >= 0.05).sum())]])
        rows.append(dict(region=name, start=s, end=e, kb=round((e - s) / 1000, 1), n_clones=len(r),
                         n_p05=int((r.Welch_p_value < 0.05).sum()), frac_p05=round((r.Welch_p_value < 0.05).mean(), 3),
                         bg_frac_p05=round((bg.Welch_p_value < 0.05).mean(), 3), mean_log2FC=round(r.log2FC_Norm.mean(), 3),
                         median_log2FC=round(r.log2FC_Norm.median(), 3), MWU_log2FC_p=round(mw, 4),
                         KS_p_dist_p=round(ks, 4), Fisher_p05_p=round(fish[1], 4), min_p=round(r.Welch_p_value.min(), 4),
                         n_unannot=int(r.Unannotated.sum())))
    mge_tbl = pd.DataFrame(rows)
    mge_tbl.to_csv(out / "mge_region_summary.tsv", sep="\t", index=False)
    print("\n=== geNomad MGE regions vs rest of chromosome ===")
    print(mge_tbl.to_string(index=False))

    # clones inside MGEs, ranked
    cols = ["MGE", "TA_Coord", "Orf", "Legacy_Locus_Tag", "Gene", "ORF_Pos_Pct", "Site_Class", "Ctrl_Norm_Mean", "Exp_Norm_Mean",
            "log2FC_Norm", "Welch_p_value", "BH_q_genome", "Exp_Reps_gt_CtrlMax", "Exp_Reps_lt_CtrlMin", "Unannotated",
            "Phold_Function", "Product"]
    m = cl[cl.MGE != ""].sort_values("Welch_p_value")
    m[cols].to_csv(out / "mge_clones_ranked.tsv", sep="\t", index=False)
    print("\n=== top clones inside geNomad MGEs by Welch p ===")
    print(m[cols].head(12).to_string(index=False))

    # --- Defense neighbourhoods (strand-aware)
    ds = pd.read_csv(a.defense_systems, sep="\t")
    sysrows = []
    for r in ds.itertuples(index=False):
        ids = str(r.protein_in_syst).split(",")
        sub = gf[gf.locus_tag.isin(ids)]
        if sub.empty:
            continue
        sysrows.append(dict(system=f"{r.type}:{r.subtype}", s=int(sub.start.min()), e=int(sub.end.max()),
                            strand=sub.strand.mode().iat[0], genes=len(ids)))
    windows = [int(x) * 1000 for x in a.windows_kb.split(",")]
    nb_rows = []
    allnb = []
    for sy in sysrows:
        for W in windows:
            lo, hi = sy["s"] - W, sy["e"] + W
            r = cl[(cl.TA_Coord >= lo) & (cl.TA_Coord <= hi)].copy()
            inside = (r.TA_Coord >= sy["s"]) & (r.TA_Coord <= sy["e"])
            # upstream/downstream relative to transcription direction of the system
            pos_up = r.TA_Coord < sy["s"]
            if sy["strand"] == "-":
                rel = np.where(inside, "within", np.where(pos_up, "downstream", "upstream"))
            else:
                rel = np.where(inside, "within", np.where(pos_up, "upstream", "downstream"))
            r["Relative_To_System"] = rel
            r["System"] = sy["system"]
            r["Window_kb"] = W // 1000
            r["Dist_to_System_bp"] = np.where(inside, 0, np.where(pos_up, sy["s"] - r.TA_Coord, r.TA_Coord - sy["e"]))
            r["BH_q_window"] = bh(r.Welch_p_value.fillna(1).values) if len(r) else []
            r["Bonf_p_window"] = np.minimum(1.0, r.Welch_p_value.fillna(1) * max(len(r), 1))
            nb_rows.append(dict(system=sy["system"], strand=sy["strand"], start=sy["s"], end=sy["e"], window_kb=W // 1000,
                                n_clones=len(r), n_p05=int((r.Welch_p_value < 0.05).sum()),
                                n_p01=int((r.Welch_p_value < 0.01).sum()), min_p=round(r.Welch_p_value.min(), 4) if len(r) else np.nan,
                                min_BH_q_window=round(r.BH_q_window.min(), 3) if len(r) else np.nan,
                                min_Bonf_window=round(r.Bonf_p_window.min(), 3) if len(r) else np.nan,
                                n_unannot=int(r.Unannotated.sum()) if len(r) else 0))
            allnb.append(r)
    nb = pd.DataFrame(nb_rows)
    nb.to_csv(out / "defense_neighborhood_summary.tsv", sep="\t", index=False)
    print("\n=== defense-system neighbourhoods (clone-level, post hoc windows) ===")
    print(nb.to_string(index=False))

    nbc = pd.concat(allnb, ignore_index=True)
    ncols = ["System", "Window_kb", "Relative_To_System", "Dist_to_System_bp", "TA_Coord", "Orf", "Legacy_Locus_Tag", "Gene",
             "ORF_Pos_Pct", "Ctrl_Norm_Mean", "Exp_Norm_Mean", "log2FC_Norm", "Welch_p_value", "BH_q_window", "BH_q_genome",
             "Exp_Reps_gt_CtrlMax", "Exp_Reps_lt_CtrlMin", "MGE", "Unannotated", "Phold_Function", "Product"]
    nbc10 = nbc[nbc.Window_kb == min(w // 1000 for w in windows)].sort_values("Welch_p_value")
    nbc.sort_values(["System", "Window_kb", "Welch_p_value"])[ncols].to_csv(out / "defense_neighborhood_clones.tsv", sep="\t", index=False)
    print("\n=== top clones within the smallest defense window, by Welch p ===")
    print(nbc10[ncols].head(15).to_string(index=False))

    # --- global: are defense neighbourhoods / MGEs enriched for signal vs everywhere else?
    near = cl.copy()
    near["near_defense"] = False
    w0 = min(windows)
    for sy in sysrows:
        near.loc[(near.TA_Coord >= sy["s"] - w0) & (near.TA_Coord <= sy["e"] + w0), "near_defense"] = True
    a1 = near[near.near_defense]
    b1 = near[~near.near_defense]
    f1 = stats.fisher_exact([[int((a1.Welch_p_value < 0.05).sum()), int((a1.Welch_p_value >= 0.05).sum())],
                             [int((b1.Welch_p_value < 0.05).sum()), int((b1.Welch_p_value >= 0.05).sum())]])
    print(f"\n[global] clones within +/-{w0//1000} kb of a defense system: {len(a1)}  p<0.05: {int((a1.Welch_p_value<0.05).sum())} "
          f"({(a1.Welch_p_value<0.05).mean():.3f}) vs elsewhere {(b1.Welch_p_value<0.05).mean():.3f}; Fisher p={f1[1]:.3f}")

    # --- unannotated hits genome-wide
    un = cl[cl.Unannotated].sort_values("Welch_p_value")
    un_cols = ["TA_Coord", "Orf", "Legacy_Locus_Tag", "ORF_Pos_Pct", "ORF_Region", "Ctrl_Norm_Mean", "Exp_Norm_Mean", "log2FC_Norm",
               "Welch_p_value", "BH_q_genome", "Exp_Reps_gt_CtrlMax", "Exp_Reps_lt_CtrlMin", "MGE", "Phold_Function", "Product"]
    un[un_cols].to_csv(out / "unannotated_clones_ranked.tsv", sep="\t", index=False)
    print(f"\n=== {len(un)} clones fall in unannotated/hypothetical genes or intergenic; top by Welch p ===")
    print(un[un_cols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
