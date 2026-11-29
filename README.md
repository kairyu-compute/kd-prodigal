# TervurenCDS 0.1.0rc1

TervurenCDS is a multi-threaded, ARM64/x86_64-optimized `GPL-3.0` flavor of
upstream [`hyattpd/Prodigal v2.6.3`](https://github.com/hyattpd/Prodigal)
(commit `004218fbeb2cf54fe12d88ec2eede6a27d70ebf7`, Copyright (C) 2007-2016
University of Tennessee / UT-Battelle, Code Author: Doug Hyatt).

TervurenCDS preserves 100% of upstream Prodigal v2.6.3 CLI options and produces
byte-for-byte identical GFF3 (`-f gff`), GenBank (`-f gbk`), SCO (`-f sco`),
protein (`.faa`, `-a`), nucleotide (`.fna`, `-d`), and potential start/score
(`-s`) outputs while adding multi-threaded multi-contig execution, bounded
memory batching, native `libdeflate` `.fa.gz` input reading, and fast inline
2-bit sequence scoring.

## Key Enhancements over Stock Prodigal v2.6.3

- **Multi-threaded multi-contig execution (`-T <threads>` / `--threads <threads>`)**:
  Runs a persistent `pthreads` worker pool with dynamic work stealing across
  contigs in both metagenomic (`-p meta`) and multi-contig single-genome
  (`-p single`, after shared training) modes. Outputs are buffered per contig
  and merged in strict input contig order, guaranteeing 0 byte diffs vs
  single-threaded stock Prodigal v2.6.3.
- **Native `libdeflate` `.fa.gz` direct input reading**:
  Automatically detects single-member gzip and multi-member BGZF inputs by magic
  bytes (`0x1f 0x8b`) on both `-i <file.fa.gz>` and `stdin`, decompressing with
  `libdeflate` (falling back cleanly to `zlib` when built with
  `USE_LIBDEFLATE=0`, or plain-only with `USE_LIBDEFLATE=0 USE_ZLIB=0`).
- **Advisory `--memory-budget <SIZE>` cap and compact allocations**:
  Replaces Prodigal's static 70+ MiB upfront per-run buffers with dynamically
  sized per-contig sequence, node, and gene buffers, and bounds concurrent
  contig batch memory and worker concurrency via `--memory-budget <SIZE>`
  (for example, `64M`, `256M`, `1G`).
- **Single-thread core speedups with bit-exact parity**:
  Prunes exact dynamic-programming predecessor scans in `dprog()` using
  strand/frame index lists plus an `O(1)` monotonic deque for `5'rev->5'fwd`
  transitions (with order-independent exact tie-breaking), inlines 2-bit bitmap
  and k-mer/codon lookups, skips redundant invariant ORF GC recomputation
  across metagenomic bins sharing a translation table, caches codon-length
  `pow`/`log` factors, and uses a 64-bit upstream register window for non-SD
  motif scanning.
- **Portable C11 `-O3` compilation**:
  Compiles with zero warnings under Apple clang 21 (macOS ARM64) and GCC 14
  (Linux ARM64 and x86_64) using `-std=c11 -pedantic -Wall -O3`.

## Build

```bash
# Default build (auto-detects libdeflate; falls back cleanly to zlib)
make tervurencds

# Force zlib fallback build without libdeflate
make distclean && make USE_LIBDEFLATE=0 tervurencds
```

## Usage

```bash
# Single prokaryotic genome (plain or .fa.gz)
./tervurencds -i genome.fa -f gff -o genes.gff -a proteins.faa -d genes.fna

# Multi-threaded metagenome gene calling on plain or gzipped FASTA
./tervurencds -i metagenome.fa.gz -p meta -T 8 --memory-budget 256M \
  -f gff -o meta.gff -a meta.faa -d meta.fna

# Show all options (including all upstream Prodigal v2.6.3 flags)
./tervurencds -h
```

Note on `-t` vs `-T`: lowercase `-t <training_file>` preserves upstream Prodigal
training file reading/writing; uppercase `-T <threads>` (alias `--threads`)
sets worker thread count.

## Differential Parity Verification

```bash
python3 tests/ci_tervurencds_parity.py \
  --stock /path/to/stock-prodigal \
  --tervurencds ./tervurencds
```

## License and Attribution

TervurenCDS is distributed under the GNU General Public License v3.0 or later
([LICENSE](LICENSE)), preserving all upstream copyright notices from University
of Tennessee / UT-Battelle and Doug Hyatt. See
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for linked library licenses
(`libdeflate` MIT, `zlib` Zlib License).
