# R2 UMI recovery: why `mapped_reads` stalls near 15%, and what `--r2-relaxed` does

Audited 2026-12-07 on *M. abscessus* ATCC 19977 Himar1 TnSeq, NovaSeq X 2x151 (unpublished in-house run).

## Symptom

`.tn_stats` from a healthy-looking run:

```
# total_reads: 369764363
# trimmed_reads (reads with valid Tn prefix, and insert size>20bp): 346071709   (93.6%)
# reads1_mapped: 328307290
# reads2_mapped: 59617798
# mapped_reads: 58587743 (15.8%)
# mean_R1_genomic_length: 111.0 bp
# mean_R2_genomic_length: 25.7 bp
```

R1 is healthy and R2 is not: 94% of reads carry the Himar1 prefix, yet only 16% of pairs survive.
`reads2_mapped` is ~5x lower than `reads1_mapped`, and mean R2 genomic length is ~26 bp against
~111 bp for R1. The loss is in the R2 parse, not in alignment and not in the library.

## Cause

The Sassetti/Himar1 R2 construct is

```
const1 (GATGGCCGGTGGATTTGTG) | UMI (9 nt) | const2 (TGGTCGTGGTAT) | genomic ... | const3
```

`const1` sits in the first 19 cycles of every single cluster and is not staggered, unlike the R1
Himar1 terminus. On 2-colour SBS chemistry a monotemplate window gives the base caller no
cluster-to-cluster contrast, so those cycles are systematically miscalled. Measured on 100k R2
reads of one control sample (`tools/ta_site_probe.cpp` and a per-cycle tally):

| Cycle | Expected | Observed base composition | Mean Q |
| --- | --- | --- | --- |
| 1-21 (`const1` + UMI start) | fixed | T positions 33-57% T, the rest called C; G positions 80-96% G, the rest called A | 18-25 |
| 22-30 (UMI) | random | ~25% each | 35-40 |
| 31-42 (`const2`) | fixed | 84-99% correct | 33-40 |

So the error is directional (T->C and G->A, the 2-colour confusion pair) and confined to the
invariant prefix. TPP's rule (`pytpp/tpp_tools.py`, `extract_barcodes`) accepts `const1` with at most
one mismatch, so most reads fail, are assigned barcode `XXXXXXXXXX`, and are dropped at the
counting stage.

Measured with the unmodified binary on the first 2,000,000 read pairs of a control sample:

| | reads |
| --- | --- |
| trimmed pairs (valid Tn prefix, insert > 20 bp) | 1,847,014 |
| `const1` found with <= 1 mismatch (strict parse succeeds) | 413,356 (22.4%) |
| dropped as `XXXXXXXXXX` | 1,433,658 (77.6%) |
| `const2` found with <= 2 mismatches | 1,615,345 (87.5%) |

This is faithful TPP behaviour, not a porting bug: official `tpp` v3.3.20 on the same chemistry
reports 49,920 mapped of 174,046 trimmed (28.7%) in the repository's own 200k-pair validation.

## The dropped pairs are real

Independently of bwa, `tools/ta_site_probe.cpp` builds an exact unique-20-mer index of
`NC_010397.1` and places R1 and R2 segments directly. On the same 2M pairs:

| | result |
| --- | --- |
| R1 trimmed segments placed at a unique 20-mer | 1,760,535 / 1,847,014 (95.3%) |
| of those, landing exactly on a genomic TA | 1,758,430 (99.9% of placed) |
| strict-parse pairs whose R2 maps concordantly with its R1 (opposite strand, < 1.5 kb apart) | 370,803 / 413,356 (89.7%) |
| relaxed-only pairs whose R2 maps concordantly with its R1 | 1,053,595 / 1,200,523 (87.8%) |

The pairs TPP discards are as concordant as the ones it keeps. They are good data.

## What this does and does not change

It does **not** inflate the number of clones. Counting TA sites from every placed R1 read, with no
R2 pairing requirement at all, versus from strict pairs only:

| site set | TA sites hit |
| --- | --- |
| strict pairs | 3,793 |
| strict + relaxed pairs | 3,901 |
| all placed R1 reads (upper bound) | 3,917 |

An extra 124 sites on 3,793, i.e. +3%, and 42 of them carry a single read. A library that looks
bottlenecked in this pipeline is bottlenecked on the bench. What recovery buys is ~4x the template
depth per site and correspondingly less counting noise, not new clones.

## `--r2-relaxed`

Opt-in. When the `const1` anchor fails, fall back to locating `const2` (default <= 2 mismatches)
and take the `--umi-len` nt immediately preceding it as the UMI. `const2` is read after the base
caller has cluster contrast, so it is reliable (87.5% located above). Everything downstream, the
`(strand, tlen, UMI)` dedup key included, is unchanged.

```bash
fast_tpp extract --r1 R1.fastq.gz --r2 R2.fastq.gz --stats-tmp stats.tsv --r2-relaxed \
  | bwa mem -p -t 18 ref.fna - \
  | fast_tpp count --ref ref.fna --stats-tmp stats.tsv --output out --r1 R1.fastq.gz --r2 R2.fastq.gz
```

Effect on the same 2M pairs:

| | default | `--r2-relaxed` |
| --- | --- | --- |
| pairs with a usable UMI | 413,356 | 1,615,345 |
| pairs dropped as `XXXXXXXXXX` | 1,433,658 | 231,669 |
| mean R2 genomic length | 28.4 bp | 89.0 bp |

Without the flag, output is byte-identical to the previous revision (verified with `cmp` on the
full interleaved FASTA stream of 2M pairs). Two new counters, `r2_strict_ok` and `r2_relaxed_ok`,
are written to the extract stats file.

**Not yet measured end to end.** The projected rise in `mapped_reads` to roughly 70-75% follows
from the concordance table above; it has not been confirmed by a full `bwa mem` run, because bwa
was not available on the machine used for the audit. Run one sample both ways before adopting it
for an analysis.

## Caveat on UMI diversity

The UMI is not 9 random nt. Base composition over 100k reads shows positions 3 and 6 of the 9 are
fixed A (`NNANNANNN`), so the code space is 4^7 = 16,384, not 262,144. At a site carrying >100,000
reads, UMI x TLEN collisions saturate, so template counts at jackpot sites are compressed and the
true insertion skew is at least as extreme as reported. This is a property of the barcode oligo,
not of the software.

## Recommendation for the sequencing core

Request a staggered or variable-length R2 adapter, or a PhiX spike-in, so the first R2 cycles are
not monotemplate. R1 already has the staggered Himar1 terminus, which is exactly why R1 is clean.

## Parity with upstream TPP

Diffed against `mad-lab/transit` `src/pytpp/tpp_tools.py` (commit of 2026-12-06): `mmfind1`,
`extract_staggered`, `extract_reads`, `extract_barcodes`, `template_counts`, `samcode`,
`initialize_globals` and `set_sassetti_defaults`.

Faithfully reproduced, quirks included:

- `mmfind1`: exact-match shortcut over `0..n-m` inclusive, then a mismatch scan over `0..n-m-1`
  exclusive. The asymmetry is upstream's and is preserved.
- `extract_staggered`: prefix window test `a >= P and a <= Q`, `ADAPTER2` truncation,
  `gend - gstart < minReadLen` rejection.
- `extract_barcodes`: `const1`/`const2`/`const3` offsets, the `bend < bstart+5 or bend > bstart+15`
  rejection, `XXXXXXXXXX` for failures, `"XXX"` for a zero-length genomic part.
- `template_counts`: soft-clip rejection before the mapped counters, `XXXXXXXXXX` skipped after
  them, the flag whitelist `{0, 16, 81, 83, 97, 99}`, proper pairs `{83, 99}`, improper `{81, 97}`,
  `strand, delta = 'F', -2` and `'R', readlen`, TA call at `pos = i + 1`, and the dedup key
  `(strand, signed TLEN, barcode)`.

Known differences:

| # | Difference | Consequence |
| --- | --- | --- |
| 1 | `minReadLen` is hardcoded to 20; TRANSIT 3.3.20 exposes `-minReadLen` (3.3.10 hardcodes it too) | Only matters if that flag is used. The Sassetti default is 20 either way. |
| 2 | `--allow-improper` omits 3.3.20's 2 kb fragment-size cap on flags 81/97 | Default paths are identical, since both drop improper pairs. With the flag, this keeps pairs upstream would reject. |
| 3 | R1/R2 are paired by file order, with no header check; upstream runs `fix_paired_headers_for_bwa` | Faster and correct for lockstep FASTQ pairs. A de-synchronised pair would be silently mispaired here, where upstream would fail. |
| 4 | Single replicon only | Gated in `run_tnseq_pipeline.sh`, which falls back to official `tpp` when the reference has more than one contig. |

None of these affects a default single-replicon Sassetti run. Measured agreement, including the one
real counting difference against the PyPI build, is in [`BENCHMARK_vs_TPP.md`](BENCHMARK_vs_TPP.md).

### A note on `mm1`, and a correction

`set_sassetti_defaults` appears to set `mm1 = 100`, which would remove the `const1` requirement
almost entirely. It never takes effect: `set_attributes` is called with `override=False`, which
assigns only attributes the object does not already have, and `initialize_globals` has already set
`vars.mm1 = 1`. The Sassetti `mm1 = 100` is dead code. Verified empirically: `tpp -protocol
Sassetti` with no `-mismatches` produces results identical to `-mismatches 1` (1,847,014 trimmed,
388,058 mapped, 232,592 templates on the 2M-pair subset). So this tool's `--mm 1` default is the
correct match for upstream, and an earlier revision of these docs was wrong to say otherwise.

For the record, `--mm 100` *is* accepted here, and it is a bad idea for quantification: it yields
515,135 templates from 854,243 mapped reads, against 479,002 templates from 1,505,650 mapped reads
under `--r2-relaxed`. More templates from half the reads is not better sensitivity, it is inflated
UMI diversity, because at `mm1 = 100` the UMI is cut from a fixed offset rather than from the real
`const1` end and is therefore shifted whenever `const1` is miscalled.
