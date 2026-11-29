#!/usr/bin/env python3
"""Differential byte-for-byte parity test suite: stock Prodigal v2.6.3 vs TervurenCDS 0.1.0rc1."""

from __future__ import annotations

import argparse
import difflib
import gzip
import hashlib
import random
import subprocess
import sys
import tempfile
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

VALID_STOPS_TT11 = {"TAA", "TAG", "TGA"}
VALID_STARTS_TT11 = {"ATG", "GTG", "TTG"}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip().split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def generate_synthetic_prok_genome(path: Path, length: int = 120_000, seed: int = 2026) -> None:
    """Create a synthetic prokaryotic sequence with realistic ORFs and AGGAGG RBS motifs."""
    rng = random.Random(seed)
    codons_sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if (a + b + c) not in VALID_STOPS_TT11
    ]
    # Bias slightly toward GC-rich 3rd codon positions like bacterial genomes
    weighted_codons = codons_sense + [c for c in codons_sense if c[2] in "GC"] * 2

    chunks: list[str] = []
    cur_len = 0
    gene_idx = 0
    while cur_len < length:
        # Intergenic spacer with occasional AGGAGG Shine-Dalgarno motif
        inter_len = rng.randint(40, 120)
        inter = "".join(rng.choices("ACGT", k=inter_len))
        chunks.append(inter)
        cur_len += inter_len

        n_codons = rng.randint(120, 360)
        start_codon = rng.choices(["ATG", "GTG", "TTG"], weights=[80, 14, 6])[0]
        stop_codon = rng.choice(["TAA", "TAG", "TGA"])
        orf = start_codon + "".join(rng.choices(weighted_codons, k=n_codons)) + stop_codon
        rbs = "AGGAGG" + "".join(rng.choices("ACGT", k=7))
        unit = rbs + orf
        if gene_idx % 2 == 1:
            unit = revcomp(unit)
        chunks.append(unit)
        cur_len += len(unit)
        gene_idx += 1

    seq = "".join(chunks)[:length]
    with path.open("w", encoding="utf-8") as fh:
        fh.write(">syn_prok_chr1 synthetic prokaryotic test genome\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def generate_synthetic_metagenome(
    src_fa: Path, out_fa: Path, out_gz: Path, n_contigs: int = 12, seed: int = 2027
) -> None:
    """Generate a deterministic multi-contig metagenome FASTA and multi-member .fa.gz."""
    rng = random.Random(seed)
    src = next(iter(read_fasta(src_fa).values()))
    src_rc = revcomp(src)
    src_len = len(src)

    contig_records: list[bytes] = []
    for idx in range(1, n_contigs + 1):
        clen = 2_400 if idx == n_contigs else rng.randint(18_000, 35_000)
        pool = src if idx % 2 == 1 else src_rc
        off = ((idx - 1) * 9_731) % src_len
        raw = (pool[off:] + pool[:off])[:clen]
        if idx == 3 and clen > 4_000:
            mid = clen // 2
            raw = raw[:mid] + ("N" * 90) + raw[mid + 90 :]
        lines = [f">syn_meta_{idx:02d} len={clen}\n"]
        for p in range(0, len(raw), 80):
            lines.append(raw[p : p + 80] + "\n")
        contig_records.append("".join(lines).encode("ascii"))

    out_fa.write_bytes(b"".join(contig_records))
    # Write a multi-member concatenated gzip (two gzip members) to test BGZF/multi-member support
    mid_idx = len(contig_records) // 2
    part1 = gzip.compress(b"".join(contig_records[:mid_idx]), compresslevel=6, mtime=0)
    part2 = gzip.compress(b"".join(contig_records[mid_idx:]), compresslevel=6, mtime=0)
    out_gz.write_bytes(part1 + part2)


def run_cmd(cmd: list[str], stdin_bytes: bytes | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(
        cmd,
        input=stdin_bytes,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr.decode('utf-8', errors='replace')}"
        )
    return proc


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def assert_bytes_equal(label: str, stock_path: Path, terv_path: Path) -> None:
    b_stock = stock_path.read_bytes()
    b_terv = terv_path.read_bytes()
    if b_stock != b_terv:
        s_lines = b_stock.decode("utf-8", errors="replace").splitlines(keepends=True)
        t_lines = b_terv.decode("utf-8", errors="replace").splitlines(keepends=True)
        diff = "".join(
            list(
                difflib.unified_diff(
                    s_lines, t_lines, fromfile=f"stock:{label}", tofile=f"terv:{label}", n=2
                )
            )[:40]
        )
        raise AssertionError(
            f"Byte diff detected in {label} "
            f"(stock={len(b_stock)}B/{sha256_bytes(b_stock)[:12]}, "
            f"terv={len(b_terv)}B/{sha256_bytes(b_terv)[:12]}):\n{diff}"
        )


def parse_gff_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def verify_cds_biology(gff_path: Path, fa_path: Path, faa_path: Path, label: str) -> int:
    """Validate CDS coordinates, reading frames, start/stop codons, and RBS attributes."""
    contigs = read_fasta(fa_path)
    faa_headers: dict[str, tuple[int, int, int, str]] = {}
    faa_seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with faa_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                parts = [p.strip() for p in line[1:].split("#")]
                cur_id = parts[0]
                faa_headers[cur_id] = (int(parts[1]), int(parts[2]), int(parts[3]), parts[4])
                faa_seqs[cur_id] = []
            elif cur_id is not None:
                faa_seqs[cur_id].append(line.strip())

    cds_count = 0
    rbs_seen = set()
    start_types_seen = set()
    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            assert len(cols) == 9, f"[{label}] Malformed GFF line: {line}"
            seqid, _src, ftype, beg_s, end_s, _score, strand, phase, attrs_s = cols
            assert ftype == "CDS"
            assert phase == "0"
            beg, end = int(beg_s), int(end_s)
            seq = contigs[seqid]
            assert 1 <= beg <= end <= len(seq), f"[{label}] Out-of-bounds CDS {seqid}:{beg}-{end}"
            attrs = parse_gff_attrs(attrs_s)
            partial = attrs["partial"]
            start_type = attrs["start_type"]
            rbs_motif = attrs["rbs_motif"]
            rbs_seen.add(rbs_motif)
            start_types_seen.add(start_type)

            cds_nt = seq[beg - 1 : end]
            if strand == "-":
                cds_nt = revcomp(cds_nt)

            if partial == "00":
                assert len(cds_nt) % 3 == 0, f"[{label}] Non-multiple-of-3 complete CDS {seqid}:{beg}-{end}"
                start_codon = cds_nt[:3]
                stop_codon = cds_nt[-3:]
                assert start_codon == start_type, (
                    f"[{label}] Start codon mismatch: GFF={start_type} vs seq={start_codon}"
                )
                assert start_codon in VALID_STARTS_TT11, f"[{label}] Unexpected start {start_codon}"
                # Note: TT4 allows TGA internal, TT11 stops are TAA/TAG/TGA
                assert stop_codon in VALID_STOPS_TT11, f"[{label}] Unexpected stop {stop_codon}"

            # Cross-check against translated .faa header & length
            gene_num = attrs["ID"].split("_")[1]
            faa_id = f"{seqid}_{gene_num}"
            assert faa_id in faa_headers, f"[{label}] Missing protein {faa_id} in .faa"
            fb, fe, fstrand, _fattr = faa_headers[faa_id]
            assert fb == beg and fe == end
            assert fstrand == (1 if strand == "+" else -1)
            prot = "".join(faa_seqs[faa_id])
            if partial == "00":
                assert prot.endswith("*"), f"[{label}] Complete CDS protein missing stop '*': {faa_id}"
                assert len(prot) == len(cds_nt) // 3, f"[{label}] Protein length mismatch for {faa_id}"
            cds_count += 1

    assert cds_count > 0, f"[{label}] Expected > 0 CDS predictions"
    assert cds_count == len(faa_headers), f"[{label}] GFF vs FAA count mismatch"
    print(
        f"  [BIOLOGY OK] {label}: {cds_count} CDS validated "
        f"(start_types={sorted(start_types_seen)}, unique_rbs_motifs={len(rbs_seen)})"
    )
    return cds_count


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity tests: stock Prodigal v2.6.3 vs TervurenCDS.")
    parser.add_argument("--stock", type=Path, required=True, help="Path to stock Prodigal v2.6.3 binary")
    parser.add_argument("--tervurencds", type=Path, required=True, help="Path to tervurencds binary")
    parser.add_argument("--single-fa", type=Path, default=None, help="Single prokaryotic genome FASTA")
    parser.add_argument("--meta-fa", type=Path, default=None, help="Multi-contig metagenome FASTA")
    parser.add_argument("--meta-gz", type=Path, default=None, help="Gzipped multi-contig metagenome .fa.gz")
    parser.add_argument("--multi-single-fa", type=Path, default=None, help="Optional multi-contig single-genome FASTA")
    args = parser.parse_args()
    args.stock = args.stock.resolve()
    args.tervurencds = args.tervurencds.resolve()

    comparisons = 0

    with tempfile.TemporaryDirectory(prefix="tervurencds_parity_") as td:
        tmp = Path(td)

        single_fa = args.single_fa
        if single_fa is None:
            single_fa = tmp / "syn_single.fa"
            generate_synthetic_prok_genome(single_fa, length=120_000, seed=2026)

        meta_fa = args.meta_fa
        meta_gz = args.meta_gz
        if meta_fa is None:
            meta_fa = tmp / "syn_meta.fa"
            meta_gz = tmp / "syn_meta.fa.gz"
            generate_synthetic_metagenome(single_fa, meta_fa, meta_gz, n_contigs=12, seed=2027)
        elif meta_gz is None:
            meta_gz = tmp / "meta_multimember.fa.gz"
            raw = meta_fa.read_bytes()
            mid = len(raw) // 2
            # Split at newline boundary into 2 gzip members (verifies multi-member/BGZF handling)
            nl = raw.find(b"\n", mid)
            if nl == -1:
                nl = mid
            else:
                nl += 1
            meta_gz.write_bytes(
                gzip.compress(raw[:nl], compresslevel=6, mtime=0)
                + gzip.compress(raw[nl:], compresslevel=6, mtime=0)
            )

        single_gz = tmp / "single.fa.gz"
        single_gz.write_bytes(gzip.compress(single_fa.read_bytes(), compresslevel=6, mtime=0))

        # ------------------------------------------------------------------
        # 1. Single-genome mode (-p single): GFF, FAA, FNA, scores, GBK, SCO
        # ------------------------------------------------------------------
        print("[1/6] Single-genome mode (-p single): GFF, GBK, SCO, FAA, FNA, scores, -m/-c/-n, -t, .gz, stdin")
        s_gff, t_gff = tmp / "s_single.gff", tmp / "t_single.gff"
        s_faa, t_faa = tmp / "s_single.faa", tmp / "t_single.faa"
        s_fna, t_fna = tmp / "s_single.fna", tmp / "t_single.fna"
        s_sco_s, t_sco_s = tmp / "s_single.scores", tmp / "t_single.scores"

        run_cmd([str(args.stock), "-i", str(single_fa), "-p", "single", "-f", "gff",
                 "-o", str(s_gff), "-a", str(s_faa), "-d", str(s_fna), "-s", str(s_sco_s), "-q"])
        run_cmd([str(args.tervurencds), "-i", str(single_fa), "-p", "single", "-f", "gff",
                 "-o", str(t_gff), "-a", str(t_faa), "-d", str(t_fna), "-s", str(t_sco_s), "-q"])
        for lbl, sp, tp in [
            ("single.gff", s_gff, t_gff),
            ("single.faa", s_faa, t_faa),
            ("single.fna", s_fna, t_fna),
            ("single.scores", s_sco_s, t_sco_s),
        ]:
            assert_bytes_equal(lbl, sp, tp)
            comparisons += 1
        verify_cds_biology(t_gff, single_fa, t_faa, "single-genome")

        # Direct .fa.gz parity in -p single (exercises rewind on decompressed memory buffer)
        tz_gff, tz_faa, tz_fna = tmp / "tz_single.gff", tmp / "tz_single.faa", tmp / "tz_single.fna"
        run_cmd([str(args.tervurencds), "-i", str(single_gz), "-p", "single", "-f", "gff",
                 "-o", str(tz_gff), "-a", str(tz_faa), "-d", str(tz_fna), "-q"])
        for lbl, sp, tp in [("single.gz.gff", s_gff, tz_gff), ("single.gz.faa", s_faa, tz_faa), ("single.gz.fna", s_fna, tz_fna)]:
            assert_bytes_equal(lbl, sp, tp)
            comparisons += 1

        # Piped stdin parity (plain and gzipped stdin)
        t_stdin_gff = tmp / "t_stdin_single.gff"
        run_cmd([str(args.tervurencds), "-p", "single", "-f", "gff", "-o", str(t_stdin_gff), "-q"],
                stdin_bytes=single_fa.read_bytes())
        assert_bytes_equal("single.stdin.gff", s_gff, t_stdin_gff)
        comparisons += 1

        t_gzstdin_gff = tmp / "t_gzstdin_single.gff"
        run_cmd([str(args.tervurencds), "-p", "single", "-f", "gff", "-o", str(t_gzstdin_gff), "-q"],
                stdin_bytes=single_gz.read_bytes())
        assert_bytes_equal("single.gzstdin.gff", s_gff, t_gzstdin_gff)
        comparisons += 1

        # GBK, SCO, closed (-c), masked (-m), non-SD (-n)
        for fmt in ("gbk", "sco"):
            sp, tp = tmp / f"s_single.{fmt}", tmp / f"t_single.{fmt}"
            run_cmd([str(args.stock), "-i", str(single_fa), "-p", "single", "-f", fmt, "-o", str(sp), "-q"])
            run_cmd([str(args.tervurencds), "-i", str(single_fa), "-p", "single", "-f", fmt, "-o", str(tp), "-q"])
            assert_bytes_equal(f"single.{fmt}", sp, tp)
            comparisons += 1

        for extra_lbl, extra_flags in [
            ("closed_masked", ["-c", "-m"]),
            ("force_nonsd", ["-n"]),
        ]:
            sp, tp = tmp / f"s_{extra_lbl}.gff", tmp / f"t_{extra_lbl}.gff"
            run_cmd([str(args.stock), "-i", str(single_fa), "-p", "single", "-f", "gff", *extra_flags, "-o", str(sp), "-q"])
            run_cmd([str(args.tervurencds), "-i", str(single_fa), "-p", "single", "-f", "gff", *extra_flags, "-o", str(tp), "-q"])
            assert_bytes_equal(f"single.{extra_lbl}.gff", sp, tp)
            comparisons += 1

        # Training file (-t) write + read round-trip
        s_trn, t_trn = tmp / "s.trn", tmp / "t.trn"
        run_cmd([str(args.stock), "-i", str(single_fa), "-t", str(s_trn), "-q"])
        run_cmd([str(args.tervurencds), "-i", str(single_fa), "-t", str(t_trn), "-q"])
        s_tr_gff, t_tr_gff = tmp / "s_from_trn.gff", tmp / "t_from_trn.gff"
        run_cmd([str(args.stock), "-i", str(single_fa), "-t", str(s_trn), "-f", "gff", "-o", str(s_tr_gff), "-q"])
        run_cmd([str(args.tervurencds), "-i", str(single_fa), "-t", str(t_trn), "-f", "gff", "-o", str(t_tr_gff), "-q"])
        assert_bytes_equal("single.training_roundtrip.gff", s_tr_gff, t_tr_gff)
        comparisons += 1

        # ------------------------------------------------------------------
        # 2. Multi-contig single-genome mode (-p single -T 1 / -T 4)
        # ------------------------------------------------------------------
        print("[2/6] Multi-contig single-genome mode (-p single at -T 1 and -T 4)")
        multi_single_fa = args.multi_single_fa if args.multi_single_fa is not None else meta_fa
        ms_gff, ms_faa, ms_fna = tmp / "s_ms.gff", tmp / "s_ms.faa", tmp / "s_ms.fna"
        run_cmd([str(args.stock), "-i", str(multi_single_fa), "-p", "single", "-f", "gff",
                 "-o", str(ms_gff), "-a", str(ms_faa), "-d", str(ms_fna), "-q"])
        for thr in (1, 4):
            tm_gff, tm_faa, tm_fna = tmp / f"t_ms_T{thr}.gff", tmp / f"t_ms_T{thr}.faa", tmp / f"t_ms_T{thr}.fna"
            run_cmd([str(args.tervurencds), "-i", str(multi_single_fa), "-p", "single", "-T", str(thr),
                     "-f", "gff", "-o", str(tm_gff), "-a", str(tm_faa), "-d", str(tm_fna), "-q"])
            for lbl, sp, tp in [
                (f"multi_single_T{thr}.gff", ms_gff, tm_gff),
                (f"multi_single_T{thr}.faa", ms_faa, tm_faa),
                (f"multi_single_T{thr}.fna", ms_fna, tm_fna),
            ]:
                assert_bytes_equal(lbl, sp, tp)
                comparisons += 1

        # ------------------------------------------------------------------
        # 3. Metagenome mode (-p meta) baseline from stock Prodigal v2.6.3
        # ------------------------------------------------------------------
        print("[3/6] Metagenome mode (-p meta) stock baseline + -T 1, -T 4, -T 8 parity (GFF, FAA, FNA, scores, GBK)")
        sm_gff, sm_faa, sm_fna = tmp / "s_meta.gff", tmp / "s_meta.faa", tmp / "s_meta.fna"
        sm_scores, sm_gbk = tmp / "s_meta.scores", tmp / "s_meta.gbk"
        run_cmd([str(args.stock), "-i", str(meta_fa), "-p", "meta", "-f", "gff",
                 "-o", str(sm_gff), "-a", str(sm_faa), "-d", str(sm_fna), "-s", str(sm_scores), "-q"])
        run_cmd([str(args.stock), "-i", str(meta_fa), "-p", "meta", "-f", "gbk",
                 "-o", str(sm_gbk), "-q"])

        for thr in (1, 4, 8):
            tm_gff = tmp / f"t_meta_T{thr}.gff"
            tm_faa = tmp / f"t_meta_T{thr}.faa"
            tm_fna = tmp / f"t_meta_T{thr}.fna"
            tm_scores = tmp / f"t_meta_T{thr}.scores"
            tm_gbk = tmp / f"t_meta_T{thr}.gbk"

            run_cmd([str(args.tervurencds), "-i", str(meta_fa), "-p", "meta", "-T", str(thr),
                     "-f", "gff", "-o", str(tm_gff), "-a", str(tm_faa), "-d", str(tm_fna),
                     "-s", str(tm_scores), "-q"])
            run_cmd([str(args.tervurencds), "-i", str(meta_fa), "-p", "meta", "--threads", str(thr),
                     "-f", "gbk", "-o", str(tm_gbk), "-q"])

            for lbl, sp, tp in [
                (f"meta_T{thr}.gff", sm_gff, tm_gff),
                (f"meta_T{thr}.faa", sm_faa, tm_faa),
                (f"meta_T{thr}.fna", sm_fna, tm_fna),
                (f"meta_T{thr}.scores", sm_scores, tm_scores),
                (f"meta_T{thr}.gbk", sm_gbk, tm_gbk),
            ]:
                assert_bytes_equal(lbl, sp, tp)
                comparisons += 1
        verify_cds_biology(tmp / "t_meta_T8.gff", meta_fa, tmp / "t_meta_T8.faa", "metagenome-T8")

        # ------------------------------------------------------------------
        # 4. Direct .fa.gz input parity in -p meta (multi-member/BGZF safe)
        # ------------------------------------------------------------------
        print("[4/6] Direct .fa.gz input parity in -p meta (-T 4)")
        tgz_gff, tgz_faa, tgz_fna = tmp / "t_metagz.gff", tmp / "t_metagz.faa", tmp / "t_metagz.fna"
        tgz_gbk = tmp / "t_metagz.gbk"
        run_cmd([str(args.tervurencds), "-i", str(meta_gz), "-p", "meta", "-T", "4",
                 "-f", "gff", "-o", str(tgz_gff), "-a", str(tgz_faa), "-d", str(tgz_fna), "-q"])
        run_cmd([str(args.tervurencds), "-i", str(meta_gz), "-p", "meta", "-T", "4",
                 "-f", "gbk", "-o", str(tgz_gbk), "-q"])
        for lbl, sp, tp in [
            ("meta_gz.gff", sm_gff, tgz_gff),
            ("meta_gz.faa", sm_faa, tgz_faa),
            ("meta_gz.fna", sm_fna, tgz_fna),
            ("meta_gz.gbk", sm_gbk, tgz_gbk),
        ]:
            assert_bytes_equal(lbl, sp, tp)
            comparisons += 1

        # ------------------------------------------------------------------
        # 5. Advisory --memory-budget parity + -m masking in -p meta -T 4
        # ------------------------------------------------------------------
        print("[5/6] Advisory --memory-budget (48M and 128M) and -m masking parity in -p meta")
        for mb in ("48M", "128M"):
            tmb_gff, tmb_faa = tmp / f"t_mb_{mb}.gff", tmp / f"t_mb_{mb}.faa"
            run_cmd([str(args.tervurencds), "-i", str(meta_fa), "-p", "meta", "-T", "8",
                     "--memory-budget", mb, "-f", "gff", "-o", str(tmb_gff), "-a", str(tmb_faa), "-q"])
            assert_bytes_equal(f"meta_budget_{mb}.gff", sm_gff, tmb_gff)
            assert_bytes_equal(f"meta_budget_{mb}.faa", sm_faa, tmb_faa)
            comparisons += 2

        sm_mask_gff, tm_mask_gff = tmp / "s_meta_m.gff", tmp / "t_meta_m.gff"
        run_cmd([str(args.stock), "-i", str(meta_fa), "-p", "meta", "-m", "-f", "gff", "-o", str(sm_mask_gff), "-q"])
        run_cmd([str(args.tervurencds), "-i", str(meta_fa), "-p", "meta", "-m", "-T", "4", "-f", "gff", "-o", str(tm_mask_gff), "-q"])
        assert_bytes_equal("meta_masked_T4.gff", sm_mask_gff, tm_mask_gff)
        comparisons += 1

        # ------------------------------------------------------------------
        # 6. CLI error handling sanity checks
        # ------------------------------------------------------------------
        print("[6/6] CLI validation checks (-v, -h, invalid -T, invalid --memory-budget)")
        ver = run_cmd([str(args.tervurencds), "-v"])
        assert b"TervurenCDS" in ver.stderr and b"2.6.3" in ver.stderr
        hlp = run_cmd([str(args.tervurencds), "-h"])
        assert b"--threads" in hlp.stderr and b"--memory-budget" in hlp.stderr

        bad_t = subprocess.run([str(args.tervurencds), "-T", "0"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert bad_t.returncode != 0, "Expected non-zero exit for -T 0"
        bad_mb = subprocess.run([str(args.tervurencds), "--memory-budget", "bogus"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert bad_mb.returncode != 0, "Expected non-zero exit for --memory-budget bogus"

    print(f"\nPASS: All {comparisons}/{comparisons} byte-for-byte differential comparisons had 0 diffs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
