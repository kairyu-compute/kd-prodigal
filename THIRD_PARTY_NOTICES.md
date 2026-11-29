# Third-Party Notices for TervurenCDS 0.1.0rc1

TervurenCDS 0.1.0rc1 is licensed under the GNU General Public License version 3
or later (`GPL-3.0-or-later`), preserving the copyleft license and copyright
notices of upstream `hyattpd/Prodigal v2.6.3` verbatim in `LICENSE`.

## Upstream C Codebase

| Component | Version / Pin | Upstream Commit SHA | Copyright | License |
| :--- | :--- | :--- | :--- | :--- |
| `hyattpd/Prodigal` | `v2.6.3` (February 2016) | `004218fbeb2cf54fe12d88ec2eede6a27d70ebf7` | Copyright (C) 2007-2016 University of Tennessee / UT-Battelle (Code Author: Doug Hyatt) | GPL-3.0-or-later |

## Linked System Libraries

All optional and runtime libraries linked by `tervurencds` are strictly
GPL-3.0-compatible:

| Library | License | Compatibility with GPL-3.0 | Role in TervurenCDS |
| :--- | :--- | :--- | :--- |
| `libdeflate` | MIT | GPL-3.0 compatible | Fast native single-member and multi-member `.fa.gz` / BGZF input decompression (default when detected) |
| `zlib` | Zlib License | GPL-3.0 compatible | Clean fallback `.fa.gz` input decompression when built with `USE_LIBDEFLATE=0` |
| POSIX Threads (`pthread`) | OS runtime | System library exception | Multi-threaded contig worker pool (`-T` / `--threads`) |
| Standard C Math (`libm`) | OS runtime | System library exception | Transcendental math (`log`, `exp`, `pow`, `sqrt`) |

## Modification Notice (GPL-3.0 Section 5(a))

TervurenCDS 0.1.0rc1 (2026) modifies upstream Prodigal v2.6.3 to add:
- Multi-threaded multi-contig execution via a persistent `pthreads` worker pool
  (`-T <threads>` / `--threads <threads>`) with deterministic contig-order
  output merging.
- Advisory `--memory-budget <SIZE>` bounding on concurrent contig batches and
  effective worker count.
- Native `libdeflate` `.fa.gz` direct input reading (with `zlib` and plain-text
  fallbacks).
- Pruned exact dynamic-programming predecessor indexing and `O(1)` monotonic
  deque transitions in `dprog.c`, inline 2-bit sequence/codon/k-mer access,
  hoisted invariant ORF GC and length-factor caching, dynamic per-contig buffer
  sizing, and C11 `-Wall -pedantic` warning cleanups for Apple clang and GCC 14
  across ARM64 and x86_64.
