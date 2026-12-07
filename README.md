# transit-in-c

A high-throughput, zero-disk streaming C++ preprocessor (`fast_tpp`) and end-to-end TnSeq analysis pipeline built as a drop-in companion to the original **TRANSIT / TPP** suite for modern ultra-deep sequencing (e.g., Illumina NovaSeq X, 100M–400M+ read pairs per sample).

---

## Credits & Upstream Attribution

This repository builds directly on — and is designed to feed seamlessly into — the original **TRANSIT** and **TPP (Tn-Seq Pre-Processor)** software developed by the Ioerger and Sassetti laboratories:

- **Original TRANSIT / TPP repository:** [mad-lab/transit](https://github.com/mad-lab/transit) (Thomas R. Ioerger, Michael A. DeJesus, Chaitra Ambadipudi, and collaborators)
- **Primary TRANSIT citation:** DeJesus MA, Ambadipudi C, Baker R, Sassetti C, Ioerger TR (2015). *TRANSIT — A Software Tool for Himar1 TnSeq Analysis.* PLOS Computational Biology 11(10): e1004401. https://doi.org/10.1371/journal.pcbi.1004401
- **Sassetti / Himar1 UMI protocol:** Long JE, DeJesus M, Ward D, Baker RE, Ioerger T, Sassetti CM (2015). *Identifying Essential Genes in Mycobacterium tuberculosis by Global Phenotypic Profiling.* Methods in Molecular Biology 1279: 79–95.
- **BWA aligner:** Li H (2013). *Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.* arXiv:1303.3997.
- **Curated mycobacteriophage host-factor biology:** Wetzel et al. (2023) *Nat Microbiol*, Dulberger et al. (2023) *Nat Microbiol*, Malmsheimer et al. (2024) *mBio*, Foubert et al. (2026) *mBio*, Guerrero-Bustamante et al. (2026) *mBio*.

`fast_tpp` reproduces TPP's Sassetti/Himar1 trimming, UMI extraction, SAM filtering, and TA-site
template deduplication rules, outputting standard `.wig`, `.counts`, and `.tn_stats` files for
downstream statistical analysis with official `transit` (`resampling`, `utest`, `pathway_enrichment`).

> **Match `--mm` to the `tpp` run you are comparing against.** Parity holds at equal mismatch
> tolerance. It does *not* hold at each tool's own default: `fast_tpp` defaults to `--mm 1`
> (upstream's `initialize_globals` default), whereas `tpp -protocol Sassetti` calls
> `set_sassetti_defaults`, which sets `mm1 = 100`. At 100, upstream's `mmfind1` mismatch scan
> returns index 0 for any query it cannot match exactly, so the `const1` anchor effectively
> disappears and only `const2` must match exactly. Measured on 60,000 real read pairs, that moves
> the R2 barcode pass rate from 21.5% to 48.8% of trimmed reads, and trims 4.7% of reads at
> offset 0 with no prefix actually present. Pass `--mm 100` to `fast_tpp` to reproduce the
> protocol-default behaviour, or `-mismatches 1` to `tpp` to reproduce the table below.
> See [`docs/R2_UMI_RECOVERY.md`](docs/R2_UMI_RECOVERY.md#parity-with-upstream-tpp).

---

## Why C/C++, and How This Helps the TnSeq Community

### The Scaling Problem with Modern Sequencing Depth
Original Python TPP was engineered for HiSeq/NextSeq datasets of ~5–20 million read pairs per sample. On modern NovaSeq X datasets (100M–370M+ paired-end reads per sample), Python TPP hits three severe bottlenecks:

1. **Disk explosion (~500–800 GB per sample):** TPP decompresses `.fastq.gz` in-place and sequentially writes nine uncompressed intermediate files (`.fastq`, `.reads1/2`, `.trimmed1/2`, `.barcodes1/2`, `.genomic2`, and `.sam`) before counting.
2. **Memory exhaustion (~120–150 GB RAM per sample):** During `template_counts()`, TPP loads every read ID and barcode into an in-memory Python dictionary and accumulates every mapped read in a Python list prior to deduplication, frequently triggering OOM kills on standard workstations and HPC nodes.
3. **Single-threaded Python I/O:** Iterating over hundreds of millions of FASTQ/FASTA/SAM lines across nine passes in interpreted Python takes hours per sample even when dozens of CPU cores sit idle.

### Why Compiled C/C++ (`g++ -O3 -march=native -lz`)?
- **Zero-friction portability for labs and HPC clusters:** `g++` and `zlib` are pre-installed on virtually every Linux workstation, WSL2 environment, and academic HPC cluster. `fast_tpp.cpp` compiles in ~2 seconds into a single ~66 KB native binary with no extra package managers or runtime dependencies (achieving essentially the same native SIMD throughput as Rust on this `zlib` + `bwa mem`-bound workload, without requiring users to install a Rust toolchain on restricted cluster nodes).
- **Zero intermediate files (Unix streaming pipeline):** `fast_tpp extract` streams directly from `.fastq.gz` via `zlib`, trims the staggered Himar1 terminus and Adapter 3.1 UMI in memory, embeds the 9-nt UMI directly in the read header (`>idx|UMI`), and pipes interleaved FASTA straight into `bwa mem -p` stdin. `fast_tpp count` consumes `bwa mem`'s SAM stdout directly and deduplicates `(strand, tlen, UMI)` on the fly at genomic `TA` coordinates.
- **Eliminates the barcode dictionary in RAM:** Embedding the UMI in the read name removes both the `.barcodes` files on disk and the tens-of-gigabytes Python lookup dictionary in RAM.

### Validated Parity & Benchmark (200,000 Real *M. abscessus* ATCC 19977 Read Pairs)

Head-to-head validation against official TRANSIT v3.3.20 `tpp`
(`-protocol Sassetti -bwa-alg mem -flags "-t 16"`, with `mm1 = 1` on both sides; see the note above
on the protocol default):

| Metric | Official Python `tpp` | Streaming C++ `fast_tpp` |
| :--- | :---: | :---: |
| **TA sites compared (all rows, counts equal)** | Reference baseline | **91,240 / 91,240 (100.0000%)** |
| **Max absolute count difference** | — | **0** (Pearson *r* = **1.000000**) |
| **Trimmed / Mapped / Unique Templates** | 174,046 / 49,920 / 45,867 | 174,046 / 49,920 / 45,867 |
| **Wall time (200k pairs)** | 18.95 s (pre-unzipped FASTQ) | **1.41 s** (direct from `.fastq.gz`) |
| **Per-sample speedup** | 1× | **13.4×** (+ zero unzip wait) |
| **Peak scratch disk (370M pairs)** | ~780 GB / sample | **~0 GB** (~2 MB final outputs) |
| **Peak RAM (370M pairs)** | ~120–150 GB | **~2–4 GB / sample** |

Because each sample requires almost no scratch disk and only a few gigabytes of RAM, multi-sample experiments can run **all samples concurrently** across multi-core workstations (e.g., 6 samples × 18 `bwa mem` threads = 108+ active alignment threads), reducing a multi-hour, crash-prone preprocessing step to minutes.

---

## Known Chemistry Caveat: R2 UMI Recovery (`--r2-relaxed`)

The Sassetti R2 construct begins with the invariant `const1` adapter and is not staggered. On
2-colour SBS chemistry (NovaSeq X) those first ~21 cycles are monotemplate and systematically
miscalled, so TPP's `<= 1` mismatch `const1` rule rejects the majority of R2 reads, which are
barcoded `XXXXXXXXXX` and dropped. `mapped_reads` then stalls near 15% of total reads even though
>93% of reads carry a valid Himar1 prefix. This is upstream TPP behaviour, faithfully reproduced
here, not a porting bug.

`fast_tpp extract --r2-relaxed` falls back to anchoring on `const2` when `const1` fails. Without
the flag, output is byte-identical to plain TPP. On 2M real read pairs it lifts usable-UMI pairs
from 413k to 1.615M (22% -> 87% of trimmed) and mean R2 genomic length from 28 to 89 bp. An
aligner-free check (`tools/ta_site_probe.cpp`) shows the recovered pairs are as concordant as the
retained ones (88% vs 90%), and that recovery adds template depth rather than clones (+3% TA sites).

Measurements, caveats, and the UMI-diversity footnote: [`docs/R2_UMI_RECOVERY.md`](docs/R2_UMI_RECOVERY.md).

---

## Pipeline Overview

1. **FastQC (concurrent background workers):** Runs per-FASTQ quality reports in parallel without blocking alignment.
2. **Preprocessing (`fast_tpp` → `bwa mem -p` → `fast_tpp count`):** Zero-disk Sassetti/Himar1 trimming, UMI extraction, alignment, and TA-site deduplication (falls back to official `tpp` for non-Sassetti or multi-contig runs).
3. **Skew & Dominant-Mutant QC (`tnseq_qc_and_annotate.py qc`):** Computes `.wig` and `.tn_stats` metrics (`Density`, `NZMean`, `NZMedian`, `MaxRead`, `Skewness`, `Kurtosis`, primer/vector %) and flags high skew (`Skewness > 30` or `MaxRead >= 100,000`).
4. **TRANSIT Differential Analysis:** Runs `transit resampling -n TTR`, automatically adding parallel `resampling -n betageom -winz` and Mann-Whitney `utest` if phage selection induces dominant-mutant skew.
5. **Host-Factor & Single-Gene Outlier Annotation (`tnseq_qc_and_annotate.py annotate`):** Annotates hits against a curated mycobacteriophage host-factor panel (TPP, GPL/S-to-R, MGLP, `mshC`, `MSMEG_4252`/`MAB_1979`, `lsr2`) and flags single-gene pathway outliers.
6. **Parallel TRANSIT GO Enrichment (`run_transit_go_and_summary.sh`):** Runs Ontologizer (`-M ONT`), directional Fisher's Exact Test (`-M FET -focusLFC pos/neg`), and threshold-free `-M GSEA` in parallel.
7. **Summary, Saturation Benchmark & Clone-Level Rescue Suite (`tnseq_summarize_results.py`):** Outputs `summary_report.md`, prioritized receptor/host-factor tables, control replicate rarefaction & saturation benchmark against Rifat et al. (2021, *mBio*, 85.7% ATCC 19977 TA saturation), a curated host-factor coverage audit (distinguishing untested/absent genes from neutral hits), a **site/clone-level replicate enrichment module** (rescuing single-insertion hits in bottlenecked or low-saturation clinical NTM libraries), and 6 publication-ready figures (300 dpi PNG + PDF).

---

## Quick Start

### 1. Compile `fast_tpp`
```bash
g++ -O3 -march=native -std=c++17 pipeline/fast_tpp.cpp -lz -o fast_tpp
# Place inside your transit conda environment's bin/ directory so run_tnseq_pipeline.sh auto-detects it:
cp fast_tpp "$CONDA_PREFIX/bin/fast_tpp"
```

### 2. Build GO Reference Files (Optional, for GO Enrichment)
```bash
python pipeline/build_go_reference.py \
  --gff pipeline/ref/ATCC_19977/ATCC_19977_chr.gff \
  --locus-map pipeline/ref/ATCC_19977/ATCC_19977_locus_map.tsv \
  --outdir pipeline/ref/ATCC_19977 \
  --download-obo
```

### 3. Run End-to-End Pipeline
```bash
bash pipeline/run_tnseq_pipeline.sh \
  --samples samples.tsv \
  --outdir results_run1 \
  --jobs 6 \
  --bwa-threads 18
```

`samples.tsv` format (tab-separated):
```tsv
sample_id	condition	r1_fastq	r2_fastq
Ctrl_1	ctrl	/path/to/Ctrl_1_R1.fastq.gz	/path/to/Ctrl_1_R2.fastq.gz
Exp_1	exp	/path/to/Exp_1_R1.fastq.gz	/path/to/Exp_1_R2.fastq.gz
```

---

## License

Intended for release under the **GNU General Public License v3.0 (GPL-3.0)** in alignment with upstream [mad-lab/transit](https://github.com/mad-lab/transit). Please cite the original TRANSIT/TPP and BWA publications when using this workflow.
