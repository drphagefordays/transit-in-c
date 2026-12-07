# Benchmark: `fast_tpp` vs official TRANSIT `tpp`

Independent re-run, 2026-12-07. Everything below was measured, not projected.

![Benchmark: fast_tpp vs official TRANSIT tpp](benchmark_vs_tpp.png)

*Regenerate with `python3 tools/make_benchmark_figure.py` (needs matplotlib and the `.wig`
outputs of both tools).*

## Method

| | |
| --- | --- |
| Input | first **2,000,000 read pairs** of one control sample (2 x 151 nt, NovaSeq X), taken as `zcat \| head` so neither tool ever saw the full 200 GB dataset |
| Reference | `ATCC_19977_chr.fna`, `NC_010397.1`, 5,067,172 bp, 91,240 TA sites |
| Aligner | `bwa` 0.7.17-r1188, `mem`, `-t 8`, same index for both |
| Official tool | `tnseq-transit` 3.3.10.post1 (the current PyPI build), `tpp -protocol Sassetti -bwa-alg mem` |
| This tool | `fast_tpp` at `audit/r2-relaxed-umi-recovery` |
| Host | 8-core Linux container |

Reproduce with:

```bash
zcat SAMPLE_R1.fastq.gz | head -8000000 | gzip -1 > r1_2M.fq.gz
zcat SAMPLE_R2.fastq.gz | head -8000000 | gzip -1 > r2_2M.fq.gz
pip install --no-deps tnseq-transit && pip install numpy scipy statsmodels scikit-learn
tpp -bwa $(which bwa) -bwa-alg mem -protocol Sassetti -ref ref.fna \
    -reads1 r1_2M.fq.gz -reads2 r2_2M.fq.gz -output tpp_out/B1 -flags "-t 8"
fast_tpp extract --r1 r1_2M.fq.gz --r2 r2_2M.fq.gz --stats-tmp st.tsv \
  | bwa mem -p -t 8 ref.fna - \
  | fast_tpp count --ref ref.fna --stats-tmp st.tsv --output fast_out/B1 \
      --r1 r1_2M.fq.gz --r2 r2_2M.fq.gz
```

## 1. Extraction layer: bit-for-bit identical

`tpp` keeps its intermediates, so the parse can be compared read by read rather than in aggregate.
Over all **1,847,014** trimmed pairs, comparing `tpp`'s `.trimmed1`, `.genomic2` and `.barcodes2`
against the interleaved FASTA `fast_tpp extract` emits:

| Field | Mismatches |
| --- | --- |
| R1 genomic segment | **0 / 1,847,014** |
| R2 genomic segment | **0 / 1,847,014** |
| UMI | **0 / 1,847,014** |

Every aggregate from the extract stage matches exactly as well: 2,000,000 total reads, 1,847,014
trimmed, 401,637 truncated, 181 primer, 145 vector, 311 adapter, 3 misprimed, mean R1 109.0 bp,
mean R2 28.4 bp.

## 2. Counting layer: one real difference, and it is upstream's

| Metric | official `tpp` 3.3.10 | `fast_tpp` | ratio |
| --- | --- | --- | --- |
| mapped reads | 388,058 | 386,323 | 0.9955 |
| read count (TA sites) | 387,309 | 385,732 | 0.9959 |
| **template count** | **232,592** | **231,769** | **0.9965** |
| TA sites hit | 3,837 | 3,832 | -5 sites |
| max templates at a site | 7,578 | 7,544 | both at coord 131,175 |
| NZ mean | 60.6 | 60.5 | |

`.wig` compared site by site over all 91,240 TA sites:

- coordinate sets **identical**
- Pearson **r = 0.99999523**
- **532 of 91,240 sites differ (0.583%)**; sum of absolute differences is **0.354%** of the total
- largest single difference **34 templates**, at the jackpot site 131,175 (7,578 vs 7,544)
- 5 sites non-zero in `tpp` and zero here; **0** sites the other way

**Cause.** The 1,735 extra reads `tpp` 3.3.10 counts are all **supplementary (chimeric)
alignments**: flags 2115, 2131, 2147 and 2163, each carrying bit `0x800`. Version 3.3.10 keeps a
record when the read-1 bit and the properly-paired bit are both set and never tests `0x800`, so
supplementary alignments of the same fragment are counted again. TRANSIT 3.3.20 replaced that test
with the explicit whitelist `{0, 16, 81, 83, 97, 99}`, which excludes them, and that is what
`fast_tpp` implements.

**Proof.** Applying 3.3.20's `template_counts` rule to official `tpp`'s **own SAM file** reproduces
`fast_tpp`'s `.wig` exactly:

| | emulated 3.3.20 on tpp's SAM | `fast_tpp` |
| --- | --- | --- |
| templates | 231,769 | 231,769 |
| sites differing | **0** | |
| max absolute difference | **0** | |

So the two tools agree exactly on the rule they share. The 0.35% gap is 3.3.10 double-counting
chimeric alignments, and `fast_tpp` is the correct side of it. Compare against 3.3.20 or newer, not
against the PyPI build, if you want exact equality.

## 3. Performance and scratch disk

| | official `tpp` | `fast_tpp` |
| --- | --- | --- |
| wall time, 2M pairs, 8 threads | **233 s** | **33 s** (7.1x) |
| intermediate files written | 2,539 MB | **3 MB** |
| input decompressed in place | 1,450 MB (both `.fastq.gz` expanded beside the input) | none, reads `.gz` directly |
| total scratch | **~3,989 MB** | **3 MB** |

Scaled to a 370M-pair sample that is roughly **740 GB per sample** for `tpp`, which is why
decompressing a 200 GB dataset becomes ~1 TB and fails on a normal workstation. `fast_tpp`'s
footprint does not grow with read depth, because nothing but the final `.wig`, `.counts` and
`.tn_stats` is written.

## 4. R2 UMI recovery

Same input, same aligner, `fast_tpp` only. Background in [`R2_UMI_RECOVERY.md`](R2_UMI_RECOVERY.md).

| Mode | mapped reads | % of input | templates | TA sites hit | mean R2 genomic |
| --- | --- | --- | --- | --- | --- |
| default (parity with `tpp`) | 386,323 | 19.3% | 231,769 | 3,832 | 28.4 bp |
| `--r2-relaxed` | **1,505,650** | **75.3%** | 479,002 | 3,943 | 89.0 bp |
| `--mm 100` (not recommended) | 854,243 | 42.7% | 515,135 | 3,934 | 28.4 bp |

`--r2-relaxed` raises usable depth **3.90x** in mapped reads and **2.07x** in templates. The earlier
projection of 70-75% mapped was close; the measured value is 75.3%.

It adds **111 TA sites (+2.9%)**, which confirms the point that matters biologically: recovering R2
buys depth, not clones. A library that looks bottlenecked here is bottlenecked on the bench.

`--mm 100` is shown only as a caution. It reports *more* templates than `--r2-relaxed` from *half*
the mapped reads, which is inflated UMI diversity rather than better sensitivity: at that setting
the UMI is cut from a fixed offset instead of from the real `const1` end, so it is shifted whenever
`const1` is miscalled. Do not use it for quantification.

## Replication on a second sample

Everything above is one control sample. The same comparison on 2,000,000 pairs of a **challenged**
sample reproduces every finding:

| | control sample | challenged sample |
| --- | --- | --- |
| trimmed pairs compared read by read | 1,847,014 | 1,796,379 |
| R1 genomic / R2 genomic / UMI mismatches | **0 / 0 / 0** | **0 / 0 / 0** |
| 3.3.20 rule on `tpp`'s SAM vs `fast_tpp` | **identical** (231,769 templates, 0 sites differ) | **identical** (213,430 templates, 0 sites differ) |
| vs `tpp` 3.3.10: Pearson r | 0.99999523 | 0.99999788 |
| vs `tpp` 3.3.10: template gap | 0.354% | 0.176% |
| supplementary alignments double-counted by 3.3.10 | 1,735 | 674 |

The size of the gap tracks the number of supplementary alignments in that sample, which is what the
explanation predicts.

## How much validation is enough?

Across both samples the extraction layer was compared **exhaustively**, read by read, over
**3,643,393** reads with **zero** mismatches. By the rule of three that bounds any residual
per-read defect at **p <= 8.2e-7**, i.e. fewer than 1 read in 1.2 million. At a 370M-pair sample that
is at most a few hundred reads, well under 0.001% of templates.

More importantly, the counting comparison is **not statistical**. Feeding `tpp`'s own SAM through
3.3.20's rule and getting a byte-identical `.wig` is a deterministic check on the shared input: it
removes the aligner, the depth and the sample as variables. A larger subset cannot strengthen a
result that is already exact.

Two things a 2M-pair subset genuinely does *not* settle, and neither is a parity question:

1. **Behaviour at jackpot depth.** The deepest site here holds ~7,500 templates; the full sample
   reaches ~112,000 reads at one site. That is a memory and UMI-saturation question, not a
   correctness one, and the full pipeline has already run at that depth.
2. **The size of the `--r2-relaxed` gain on the real dataset.** The +2.9% TA sites is a
   subset-level number. Only a full-depth run over all samples settles what recovery does to
   saturation, and that run needs `fast_tpp` alone, so it costs CPU and no disk.

Running official `tpp` at full depth is not an option on the hardware this targets: ~740 GB of
scratch per sample against 425 GB free. The benchmark would be limited by the very constraint it
documents.

## Summary

- Extraction is exactly equivalent, read by read.
- Counting is exactly equivalent to TRANSIT 3.3.20's rule, verified on `tpp`'s own alignments.
- The 0.35% difference against PyPI's 3.3.10 is that build counting supplementary alignments.
- 7.1x faster on 8 threads, and scratch disk goes from ~740 GB per sample to a few megabytes.
- `--r2-relaxed` recovers 3.9x the mapped reads lost to the unstaggered R2 adapter, without
  changing the number of clones detected.
- Replicated on a second sample; extraction compared read by read over 3.64M reads, zero
  mismatches.
