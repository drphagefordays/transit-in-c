#!/usr/bin/env python3
"""
Build ATCC 19977 Gene Ontology (GO) reference files for TRANSIT pathway_enrichment
and gene feature metadata for TnSeq receptor/host-factor prediction.

Outputs in --outdir:
  - ATCC_19977_GO_associations.tsv  (2-col: MAB_RSxxxxx <tab> GO:xxxxxxx)
  - ATCC_19977_GO_terms.tsv         (2-col: GO:xxxxxxx <tab> description [aspect])
  - ATCC_19977_gene_features.tsv    (gene coords, legacy MAB_xxxx, product, GO, surface_receptor_flag)
  - go-basic.obo                    (downloaded from Gene Ontology if --download-obo is set)
"""

import argparse
import csv
import re
import urllib.request
from pathlib import Path
from urllib.parse import unquote

SURFACE_KEYWORDS = [
    "cell wall", "cell envelope", "mycomembrane", "outer membrane", "plasma membrane",
    "membrane protein", "transmembrane", "lipoprotein", "glycopeptidolipid", "gpl",
    "trehalose", "polyphleate", "mycolic", "mycolyl", "arabinogalactan", "peptidoglycan",
    "lipoarabinomannan", "lipomannan", "phosphatidylinositol", "mannoside", "phthiocerol",
    "porin", "mmpl", "mmps", "abc transporter", "efflux", "permease", "transporter",
    "glycosyltransferase", "arabinosyltransferase", "mannosyltransferase",
    "polyketide synthase", "non-ribosomal peptide", "nrps", "acyltransferase",
    "methylglucose", "mglp", "capsule", "polysaccharide", "surface", "secreted",
    "esx", "type vii", "pe family", "ppe family", "mce ", "mce-", "antigen 85",
    "fbpa", "fbpb", "fbpc", "embA", "embB", "embC", "aftA", "aftB", "aftC", "aftD",
    "pbp", "penicillin-binding", "l,d-transpeptidase", "d,d-carboxypeptidase",
    "flippase", "wzx", "wzy", "lpr", "lpq", "lpp", "pks", "fadd", "papa", "mps1", "mps2",
]

SURFACE_GO_TERMS = {
    "GO:0005886",  # plasma membrane
    "GO:0016020",  # membrane
    "GO:0016021",  # integral component of membrane
    "GO:0005618",  # cell wall
    "GO:0009274",  # peptidoglycan-based cell wall
    "GO:0030313",  # cell envelope
    "GO:0009279",  # cell outer membrane
    "GO:0071555",  # cell wall organization
    "GO:0009252",  # peptidoglycan biosynthetic process
    "GO:0006629",  # lipid metabolic process
    "GO:0008610",  # lipid biosynthetic process
    "GO:0006810",  # transport
    "GO:0055085",  # transmembrane transport
    "GO:0016757",  # glycosyltransferase activity
    "GO:0016758",  # hexosyltransferase activity
    "GO:0009103",  # lipopolysaccharide biosynthetic process
    "GO:0000271",  # polysaccharide biosynthetic process
}

DEFENSE_BARRIER_KEYWORDS = [
    "restriction endonuclease", "restriction-modification", "hsdr", "hsdm", "hsds",
    "dna adenine methyltransferase", "dna cytosine methyltransferase", "site-specific dna-methyltransferase",
    "toxin-antitoxin", "type ii toxin", "antitoxin", "vapb", "vapc", "maze", "mazf",
    "rele", "relb", "pard", "pare", "higb", "higa", "abortive infection",
    "phage", "prophage", "capsid", "tail fiber", "tail protein", "holin", "terminase",
    "phage repressor", "superinfection", "crispr", "cbass", "wadjet", "gabija", "brex",
    "disarm", "retron", "viperin", "glycopeptidolipid", "mmpl4", "mps1", "mps2",
    "rmla", "rmlb", "rmlc", "rmld", "fucosyltransferase", "rhamnosyltransferase",
]


def is_defense_barrier_candidate(product: str, gene: str, start_pos: int, end_pos: int) -> tuple:
    reasons = []
    text = f"{gene} {product}".lower()
    matched_kw = [kw for kw in DEFENSE_BARRIER_KEYWORDS if kw in text]
    if matched_kw:
        reasons.append("kw:" + ",".join(sorted(set(matched_kw))[:4]))
    # ATCC 19977 intact prophage locus (MAB_1722 - MAB_1833: 1,752,760 - 1,835,095)
    if 1752000 <= start_pos <= 1836000:
        reasons.append("locus:ATCC19977_prophage(MAB_1722-1833)")
    # ATCC 19977 smooth GPL locus (MAB_4097c - MAB_4117c: 4,141,888 - 4,185,000)
    if 4141000 <= start_pos <= 4186000:
        reasons.append("locus:GPL_S_to_R(MAB_4097c-4117c)")
    if reasons:
        return True, "; ".join(reasons)
    return False, ""


def parse_gff_attrs(attr_str: str) -> dict:
    attrs = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = unquote(v)
    return attrs


def parse_go_entries(raw: str, aspect: str, term_map: dict):
    """Parse RefSeq go_function/go_process/go_component field like 'ATP binding|0005524||IEA,...'"""
    if not raw:
        return
    for chunk in raw.split(","):
        parts = chunk.split("|")
        if len(parts) >= 2 and parts[1].strip().isdigit():
            go_id = f"GO:{parts[1].strip().zfill(7)}"
            desc = parts[0].strip()
            if go_id not in term_map:
                term_map[go_id] = f"{desc} [{aspect}]"


def is_surface_candidate(product: str, gene: str, go_ids: list) -> tuple:
    text = f"{gene} {product}".lower()
    matched_kw = [kw for kw in SURFACE_KEYWORDS if kw.lower() in text]
    matched_go = [g for g in go_ids if g in SURFACE_GO_TERMS]
    if matched_kw or matched_go:
        reasons = []
        if matched_kw:
            reasons.append("kw:" + ",".join(sorted(set(matched_kw))[:4]))
        if matched_go:
            reasons.append("go:" + ",".join(sorted(set(matched_go))[:4]))
        return True, "; ".join(reasons)
    return False, ""


def main():
    ap = argparse.ArgumentParser(description="Build ATCC 19977 GO reference files from RefSeq GFF")
    ap.add_argument("--gff", required=True, help="Path to ATCC_19977_chr.gff")
    ap.add_argument("--locus-map", required=True, help="Path to ATCC_19977_locus_map.tsv")
    ap.add_argument("--outdir", required=True, help="Output directory (e.g. pipeline/ref/ATCC_19977)")
    ap.add_argument("--download-obo", action="store_true", help="Download go-basic.obo from Gene Ontology")
    args = ap.parse_args()

    gff_path = Path(args.gff)
    locus_map_path = Path(args.locus_map)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Load MAB_RS -> legacy MAB_xxxx map
    rs_to_legacy = {}
    with locus_map_path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            rs = (row.get("locus_tag") or row.get("MAB_RS") or "").strip()
            leg = (row.get("old_locus_tag") or row.get("MAB_legacy") or "").strip()
            if not rs:
                # fallback positional
                vals = list(row.values())
                if len(vals) >= 2:
                    rs, leg = vals[0].strip(), vals[1].strip()
            if rs:
                rs_to_legacy[rs] = leg

    # Also handle headerless locus_map
    if not rs_to_legacy:
        with locus_map_path.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 2 and parts[0].startswith("MAB_RS"):
                    rs_to_legacy[parts[0].strip()] = parts[1].strip()

    go_assoc = []          # (locus_tag, GO:xxxxxxx)
    go_terms = {}          # GO:xxxxxxx -> description [aspect]
    gene_features = []     # dicts
    seen_pairs = set()
    seen_genes = set()

    with gff_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            start, end, strand = parts[3], parts[4], parts[6]
            attrs = parse_gff_attrs(parts[8])
            locus_tag = attrs.get("locus_tag", "").strip()
            if not locus_tag:
                continue

            gene_name = attrs.get("gene", "").strip()
            product = attrs.get("product", "").strip()
            legacy = rs_to_legacy.get(locus_tag, attrs.get("old_locus_tag", "").strip())

            # Parse GO terms
            parse_go_entries(attrs.get("go_process", ""), "BP", go_terms)
            parse_go_entries(attrs.get("go_function", ""), "MF", go_terms)
            parse_go_entries(attrs.get("go_component", ""), "CC", go_terms)

            ont_raw = attrs.get("Ontology_term", "")
            gene_go_ids = []
            for tok in ont_raw.split(","):
                tok = tok.strip()
                if re.match(r"^GO:\d{7}$", tok):
                    gene_go_ids.append(tok)
                    if (locus_tag, tok) not in seen_pairs:
                        seen_pairs.add((locus_tag, tok))
                        go_assoc.append((locus_tag, tok))
                    if tok not in go_terms:
                        go_terms[tok] = tok

            if locus_tag not in seen_genes:
                seen_genes.add(locus_tag)
                surf_flag, surf_reason = is_surface_candidate(product, gene_name, gene_go_ids)
                def_flag, def_reason = is_defense_barrier_candidate(product, gene_name, int(start), int(end))
                gene_features.append({
                    "locus_tag": locus_tag,
                    "legacy_locus_tag": legacy,
                    "gene": gene_name,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "product": product,
                    "go_terms": ",".join(sorted(set(gene_go_ids))),
                    "surface_receptor_flag": "YES" if surf_flag else "NO",
                    "surface_evidence": surf_reason,
                    "defense_barrier_flag": "YES" if def_flag else "NO",
                    "defense_evidence": def_reason,
                })

    assoc_path = outdir / "ATCC_19977_GO_associations.tsv"
    with assoc_path.open("w", encoding="utf-8", newline="") as fh:
        for lt, go_id in sorted(go_assoc):
            fh.write(f"{lt}\t{go_id}\n")

    terms_path = outdir / "ATCC_19977_GO_terms.tsv"
    with terms_path.open("w", encoding="utf-8", newline="") as fh:
        for go_id in sorted(go_terms):
            fh.write(f"{go_id}\t{go_terms[go_id]}\n")

    feat_path = outdir / "ATCC_19977_gene_features.tsv"
    with feat_path.open("w", encoding="utf-8", newline="") as fh:
        cols = [
            "locus_tag", "legacy_locus_tag", "gene", "start", "end", "strand",
            "product", "go_terms", "surface_receptor_flag", "surface_evidence",
            "defense_barrier_flag", "defense_evidence",
        ]
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(gene_features)

    n_genes_with_go = len({lt for lt, _ in go_assoc})
    n_surf = sum(1 for r in gene_features if r["surface_receptor_flag"] == "YES")
    print(f"[OK] Wrote {assoc_path}: {len(go_assoc)} pairs across {n_genes_with_go} genes")
    print(f"[OK] Wrote {terms_path}: {len(go_terms)} unique GO terms")
    print(f"[OK] Wrote {feat_path}: {len(gene_features)} CDS ({n_surf} surface/envelope-flagged)")

    if args.download_obo:
        obo_path = outdir / "go-basic.obo"
        if obo_path.exists() and obo_path.stat().st_size > 1_000_000:
            print(f"[SKIP] {obo_path} already exists ({obo_path.stat().st_size:,} bytes)")
        else:
            url = "https://current.geneontology.org/ontology/go-basic.obo"
            print(f"[DOWNLOAD] {url} -> {obo_path}")
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req) as resp, obo_path.open("wb") as out_fh:
                out_fh.write(resp.read())
            print(f"[OK] Downloaded {obo_path} ({obo_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
