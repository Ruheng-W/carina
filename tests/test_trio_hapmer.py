"""Truth-scored unit and integration tests for CARINA v0.4.0 trio/duo hap-mer phasing and native uBAM ingestion."""
from __future__ import annotations

import hashlib
import struct
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np

from carina import assemble, find_or_build_core


def _rand_dna(rng: np.random.Generator, n: int) -> str:
    return "".join(rng.choice(list("ACGT"), size=n))


def _mutate(rng: np.random.Generator, seq: str, rate: float) -> str:
    arr = list(seq)
    n_mut = max(1, int(round(len(arr) * rate)))
    pos = rng.choice(len(arr), size=min(n_mut, len(arr)), replace=False)
    for p in pos:
        opts = [b for b in "ACGT" if b != arr[p]]
        arr[p] = str(rng.choice(opts))
    return "".join(arr)


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _sample_long(rng: np.random.Generator, seqs: list[str], cov: float, rlen: int, err: float) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    idx = 0
    for seq in seqs:
        L = len(seq)
        n = max(4, int(round(cov * L / rlen)))
        for _ in range(n):
            pos = int(rng.integers(0, max(1, L - rlen)))
            s = seq[pos : pos + rlen]
            if rng.random() < 0.5:
                s = _revcomp(s)
            if err > 0:
                s = _mutate(rng, s, err)
            out.append((f"r{idx}", s, "I" * len(s)))
            idx += 1
    return out


def _sample_short_pe(rng: np.random.Generator, seqs: list[str], cov: float, err: float = 0.002) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    idx = 0
    for seq in seqs:
        L = len(seq)
        n_pairs = int(round(cov * L / 300.0))
        for _ in range(n_pairs):
            pos = int(rng.integers(0, L - 360))
            frag = seq[pos : pos + 360]
            out.append((f"s{idx}/1", _mutate(rng, frag[:150], err), "I" * 150))
            out.append((f"s{idx}/2", _mutate(rng, _revcomp(frag[-150:]), err), "I" * 150))
            idx += 1
    return out


def _write_fq(path: Path, reads: list[tuple[str, str, str]]) -> None:
    with open(path, "w") as f:
        for name, seq, qual in reads:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _write_ubam(path: Path, reads: list[tuple[str, str, str]]) -> None:
    nt16 = {"=": 0, "A": 1, "C": 2, "M": 3, "G": 4, "R": 5, "S": 6, "V": 7, "T": 8, "N": 15}
    buf = bytearray()
    buf += b"BAM\x01"
    hdr = b"@HD\tVN:1.6\tSO:unknown\n"
    buf += struct.pack("<I", len(hdr)) + hdr + struct.pack("<i", 0)
    for name, seq, qual in reads:
        rn = name.encode("ascii") + b"\x00"
        L = len(seq)
        packed = bytearray((L + 1) // 2)
        for i, ch in enumerate(seq):
            v = nt16.get(ch.upper(), 15)
            if (i & 1) == 0:
                packed[i >> 1] |= v << 4
            else:
                packed[i >> 1] |= v
        qbytes = bytes(max(0, min(93, ord(c) - 33)) for c in qual)
        core = struct.pack("<iiBBHHHiiii", -1, -1, len(rn), 0, 4680, 0, 4, L, -1, -1, 0)
        rec = core + rn + bytes(packed) + qbytes
        buf += struct.pack("<I", len(rec)) + rec

    def _bgzf_block(raw: bytes) -> bytes:
        comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = comp.compress(raw) + comp.flush()
        bsize = len(cdata) + 26 - 1
        hdr_b = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
        crc = zlib.crc32(raw) & 0xFFFFFFFF
        return hdr_b + cdata + struct.pack("<II", crc, len(raw))

    raw_bytes = bytes(buf)
    with open(path, "wb") as f:
        for off in range(0, len(raw_bytes), 65000):
            f.write(_bgzf_block(raw_bytes[off : off + 65000]))
        f.write(_bgzf_block(b""))


def _kmers31(seq: str) -> set[str]:
    rc = _revcomp(seq)
    L = len(seq)
    out = set()
    for i in range(L - 30):
        k1 = seq[i : i + 31]
        k2 = rc[L - 31 - i : L - i]
        out.add(k1 if k1 < k2 else k2)
    return out


def _read_fa(path: Path) -> list[str]:
    seqs, cur = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        elif line.strip():
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def _purity(fa: Path, pat_u: set[str], mat_u: set[str]) -> tuple[int, int, float, float]:
    seqs = _read_fa(fa)
    tot_bp = sum(len(s) for s in seqs)
    p_tot = m_tot = wrong = 0
    for s in seqs:
        ks = _kmers31(s)
        np_ = len(ks & pat_u)
        nm_ = len(ks & mat_u)
        p_tot += np_
        m_tot += nm_
        wrong += min(np_, nm_)
    denom = p_tot + m_tot
    mix = (100.0 * wrong / denom) if denom else 0.0
    pat_pct = (100.0 * p_tot / denom) if denom else 0.0
    return len(seqs), tot_bp, mix, pat_pct


def test_trio_duo_short_parents_ubam_and_purity(tmp_path: Path) -> None:
    """Truth-31mer-scored verification of full trio (HiFi & Illumina 2x150 parents), mother-only duo, and bit-exact uBAM."""
    rng = np.random.default_rng(40401)
    base = _rand_dna(rng, 250000)
    p1 = _mutate(rng, base, 0.001)
    p2 = _mutate(rng, base, 0.001)
    m1 = _mutate(rng, base, 0.001)
    m2 = _mutate(rng, base, 0.001)
    pat_u = _kmers31(p1) - (_kmers31(m1) | _kmers31(m2))
    mat_u = _kmers31(m1) - (_kmers31(p1) | _kmers31(p2))

    child_reads = _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001)
    pat_reads = _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001)
    mat_reads = _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001)

    child_fq = tmp_path / "child.fq"
    child_ubam = tmp_path / "child.ubam"
    pat_fq = tmp_path / "pat.fq"
    mat_fq = tmp_path / "mat.fq"
    _write_fq(child_fq, child_reads)
    _write_ubam(child_ubam, child_reads)
    _write_fq(pat_fq, pat_reads)
    _write_fq(mat_fq, mat_reads)

    # 1. Full trio (HiFi parents)
    res_t = assemble(
        child_fq, tmp_path / "trio.fa",
        paternal=pat_fq, maternal=mat_fq,
        out_hap1=tmp_path / "trio_h1.fa", out_hap2=tmp_path / "trio_h2.fa",
        threads=8,
    )
    assert res_t.trio_mode == "full_trio"
    assert res_t.stats["trio_cross_hap_cuts"] > 0
    _, bp1, mix1, pat1 = _purity(tmp_path / "trio_h1.fa", pat_u, mat_u)
    _, bp2, mix2, pat2 = _purity(tmp_path / "trio_h2.fa", pat_u, mat_u)
    assert bp1 >= 240000 and bp2 >= 240000
    assert mix1 <= 2.0 and mix2 <= 2.0
    assert pat1 >= 98.0 and (100.0 - pat2) >= 98.0

    # 2. Native uBAM == FASTQ bit-exact across combined, hap1, and hap2
    assemble(
        child_ubam, tmp_path / "ubam.fa",
        paternal=pat_fq, maternal=mat_fq,
        out_hap1=tmp_path / "ubam_h1.fa", out_hap2=tmp_path / "ubam_h2.fa",
        threads=8,
    )
    for a, b in (("trio.fa", "ubam.fa"), ("trio_h1.fa", "ubam_h1.fa"), ("trio_h2.fa", "ubam_h2.fa")):
        assert hashlib.sha256((tmp_path / a).read_bytes()).hexdigest() == hashlib.sha256((tmp_path / b).read_bytes()).hexdigest()

    # 3. Full trio with Illumina 2x150 short-read parents (20x/hap)
    pat_sr = tmp_path / "pat_sr.fq"
    mat_sr = tmp_path / "mat_sr.fq"
    _write_fq(pat_sr, _sample_short_pe(rng, [p1, p2], cov=20.0, err=0.002))
    _write_fq(mat_sr, _sample_short_pe(rng, [m1, m2], cov=20.0, err=0.002))
    assemble(
        child_fq, tmp_path / "sr.fa",
        paternal=pat_sr, maternal=mat_sr,
        out_hap1=tmp_path / "sr_h1.fa", out_hap2=tmp_path / "sr_h2.fa",
        threads=8,
    )
    _, sbp1, smix1, spat1 = _purity(tmp_path / "sr_h1.fa", pat_u, mat_u)
    _, sbp2, smix2, spat2 = _purity(tmp_path / "sr_h2.fa", pat_u, mat_u)
    assert sbp1 >= 240000 and sbp2 >= 240000
    assert smix1 <= 2.0 and smix2 <= 2.0
    assert spat1 >= 98.0 and (100.0 - spat2) >= 98.0

    # 4. Mother-only duo at 0.10% het (explicit truth-scored purity + active cuts)
    res_dm = assemble(
        child_fq, tmp_path / "duo_mat.fa",
        maternal=mat_fq,
        out_hap1=tmp_path / "duo_mat_h1.fa", out_hap2=tmp_path / "duo_mat_h2.fa",
        threads=8,
    )
    assert res_dm.stats["trio_cross_hap_cuts"] > 0
    _, dbp1, dmix1, dpat1 = _purity(tmp_path / "duo_mat_h1.fa", pat_u, mat_u)
    _, dbp2, dmix2, dpat2 = _purity(tmp_path / "duo_mat_h2.fa", pat_u, mat_u)
    assert dbp1 >= 240000 and dbp2 >= 240000
    assert dmix1 <= 3.0 and dmix2 <= 3.0
    assert dpat1 >= 97.0 and (100.0 - dpat2) >= 97.0


def test_trio_uneven_density_and_half_identical_truth_scored(tmp_path: Path) -> None:
    """Full trio cleanly separates both an uneven-SNP-density diploid and a half-identical ROH diploid."""
    rng = np.random.default_rng(40409)
    base = _rand_dna(rng, 300000)

    # A. Uneven density: 0.25% het on [0..100k], 0.0% ROH on [100k..160k], 0.25% het on [160k..300k]
    def _uneven(b: str) -> str:
        return _mutate(rng, b[:100000], 0.0025) + b[100000:160000] + _mutate(rng, b[160000:], 0.0025)

    p1, p2, m1, m2 = (_uneven(base) for _ in range(4))
    pat_u = _kmers31(p1) - (_kmers31(m1) | _kmers31(m2))
    mat_u = _kmers31(m1) - (_kmers31(p1) | _kmers31(p2))
    c_fq, p_fq, m_fq = tmp_path / "uc.fq", tmp_path / "up.fq", tmp_path / "um.fq"
    _write_fq(c_fq, _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(p_fq, _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(m_fq, _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001))
    assemble(c_fq, tmp_path / "u.fa", paternal=p_fq, maternal=m_fq,
             out_hap1=tmp_path / "u_h1.fa", out_hap2=tmp_path / "u_h2.fa", threads=8)
    _, ubp1, umix1, upat1 = _purity(tmp_path / "u_h1.fa", pat_u, mat_u)
    _, ubp2, umix2, upat2 = _purity(tmp_path / "u_h2.fa", pat_u, mat_u)
    assert ubp1 >= 285000 and ubp2 >= 285000
    assert umix1 <= 3.0 and umix2 <= 3.0
    assert upat1 >= 97.0 and (100.0 - upat2) >= 97.0

    # B. Half-identical ROH family: [0..150k] completely identical, [150k..300k] 0.15% het
    def _half(b: str) -> str:
        return b[:150000] + _mutate(rng, b[150000:], 0.0015)

    hp1, hp2, hm1, hm2 = (_half(base) for _ in range(4))
    hpat_u = _kmers31(hp1) - (_kmers31(hm1) | _kmers31(hm2))
    hmat_u = _kmers31(hm1) - (_kmers31(hp1) | _kmers31(hp2))
    hc_fq, hp_fq, hm_fq = tmp_path / "hc.fq", tmp_path / "hp.fq", tmp_path / "hm.fq"
    _write_fq(hc_fq, _sample_long(rng, [hp1, hm1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(hp_fq, _sample_long(rng, [hp1, hp2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(hm_fq, _sample_long(rng, [hm1, hm2], cov=15.0, rlen=10000, err=0.001))
    assemble(hc_fq, tmp_path / "h.fa", paternal=hp_fq, maternal=hm_fq,
             out_hap1=tmp_path / "h_h1.fa", out_hap2=tmp_path / "h_h2.fa", threads=8)
    _, hbp1, hmix1, hpat1 = _purity(tmp_path / "h_h1.fa", hpat_u, hmat_u)
    _, hbp2, hmix2, hpat2 = _purity(tmp_path / "h_h2.fa", hpat_u, hmat_u)
    assert hbp1 >= 280000 and hbp2 >= 280000
    assert hmix1 <= 3.0 and hmix2 <= 3.0
    assert hpat1 >= 97.0 and (100.0 - hpat2) >= 97.0


def test_trio_shallow_wrong_and_bad_inputs_exit_2(tmp_path: Path) -> None:
    """Shallow (3x/5x), wrong/unrelated, empty, missing, or corrupt parental files and short-read child+parents exit 2."""
    core = str(find_or_build_core())
    rng = np.random.default_rng(40403)
    base = _rand_dna(rng, 120000)
    unrelated = _rand_dna(rng, 120000)
    p1 = _mutate(rng, base, 0.001)
    p2 = _mutate(rng, base, 0.001)
    m1 = _mutate(rng, base, 0.001)
    m2 = _mutate(rng, base, 0.001)

    child_fq = tmp_path / "c.fq"
    pat_3x = tmp_path / "p3x.fq"
    mat_3x = tmp_path / "m3x.fq"
    pat_5x = tmp_path / "p5x.fq"
    mat_5x = tmp_path / "m5x.fq"
    pat_ok = tmp_path / "pok.fq"
    mat_ok = tmp_path / "mok.fq"
    wrong_par = tmp_path / "wrong.fq"
    sr_fq = tmp_path / "sr.fq"
    empty_fq = tmp_path / "empty.fq"
    bad_gz = tmp_path / "bad.fq.gz"

    _write_fq(child_fq, _sample_long(rng, [p1, m1], cov=15.0, rlen=10000, err=0.001))
    _write_fq(pat_3x, _sample_long(rng, [p1, p2], cov=3.0, rlen=10000, err=0.001))
    _write_fq(mat_3x, _sample_long(rng, [m1, m2], cov=3.0, rlen=10000, err=0.001))
    _write_fq(pat_5x, _sample_long(rng, [p1, p2], cov=5.0, rlen=10000, err=0.001))
    _write_fq(mat_5x, _sample_long(rng, [m1, m2], cov=5.0, rlen=10000, err=0.001))
    _write_fq(pat_ok, _sample_long(rng, [p1, p2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(mat_ok, _sample_long(rng, [m1, m2], cov=15.0, rlen=10000, err=0.001))
    _write_fq(wrong_par, _sample_long(rng, [unrelated, _mutate(rng, unrelated, 0.001)], cov=15.0, rlen=10000, err=0.001))
    _write_fq(sr_fq, _sample_short_pe(rng, [p1], cov=20.0))
    empty_fq.write_text("")
    bad_gz.write_bytes(b"\x1f\x8b\x08\x00corrupt")

    for cmd in (
        [core, "--reads", str(child_fq), "--paternal", str(pat_3x), "--maternal", str(mat_3x), "--out", str(tmp_path / "o1.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(pat_5x), "--maternal", str(mat_5x), "--out", str(tmp_path / "o1b.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(wrong_par), "--maternal", str(mat_ok), "--out", str(tmp_path / "o1c.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(tmp_path / "missing.fq"), "--out", str(tmp_path / "o2.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(empty_fq), "--out", str(tmp_path / "o3.fa")],
        [core, "--reads", str(child_fq), "--paternal", str(bad_gz), "--out", str(tmp_path / "o4.fa")],
        [core, "--reads", str(sr_fq), "--paternal", str(pat_ok), "--out", str(tmp_path / "o5.fa")],
        [sys.executable, "-m", "carina.cli", "assemble", "--reads", str(child_fq), "--paternal", str(bad_gz), "--out", str(tmp_path / "o6.fa")],
    ):
        r = subprocess.run(cmd, capture_output=True, text=True)
        assert r.returncode == 2, f"Expected exit 2 for {cmd}, got {r.returncode}: {r.stderr}"
