#!/usr/bin/env python3
"""Master Frozen Zero-Branch-Creep CARINA v0.2.0 Benchmark Suite (Single Binary SHA-256)."""
import os, sys, json, time, subprocess, shutil, hashlib
sys.path.insert(0, "/work/genome-asm/shootout")
from eval_assembly import evaluate, read_fasta, calc_nx, calc_aun

BIN = "/work/genome-asm/carina/src/carina/_bin/carina_core"
BIN_SHA = hashlib.sha256(open(BIN, "rb").read()).hexdigest()
OUT_BENCH = "/work/genome-asm/carina/benchmarks"
WORK = "/work/genome-asm/carina_v02_final_clean_runs"
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK, exist_ok=True)

BASE_S = os.environ.get("CARINA_SYNTH_DIR", "./data/stage1_shootout")
BASE_R = os.environ.get("CARINA_BENCH_DIR", "./data")
BH_OLD = f"{BASE_R}/blind_holdout"
BH_V03 = f"{BASE_R}/blind_v06"
INC_DIR = "/work/genome-asm/shootout/real_incumbents"
SREF = f"{BASE_R}/blind_v02/references/saureus_nctc8325.fna.gz"

print(f"=== CARINA v0.2.0 FINAL FROZEN ZERO-CREEP SUITE | SHA256={BIN_SHA[:16]} ===", flush=True)

def run_wait4(cmd, timeout=600):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    deadline = t0 + timeout
    while True:
        pid, status, rusage = os.wait4(p.pid, os.WNOHANG)
        if pid == p.pid:
            rc = os.waitstatus_to_exitcode(status)
            rss = round(rusage.ru_maxrss / 1024.0, 1)
            break
        if time.perf_counter() > deadline:
            p.kill()
            _, _, rusage = os.wait4(p.pid, 0)
            rc = -9
            rss = round(rusage.ru_maxrss / 1024.0, 1)
            break
        time.sleep(0.2)
    dt = round(time.perf_counter() - t0, 2)
    p.stdout.close(); p.stderr.close()
    return rc, dt, rss

def run_carina(name, r1, r2=None, threads=32):
    fa = f"{WORK}/{name}.fa"
    gfa = f"{WORK}/{name}.gfa"
    st = f"{WORK}/{name}.stats.json"
    cmd = [BIN, "--reads", r1, "--out", fa, "--gfa", gfa, "--stats", st, "--threads", str(threads)]
    if r2: cmd += ["--reads2", r2]
    rc, dt, rss = run_wait4(cmd, timeout=600)
    stats = json.load(open(st)) if os.path.exists(st) else {}
    return rc, dt, rss, fa, stats

def gfa_to_fasta(gfa_paths, out_fa):
    seqs = []
    for p in gfa_paths:
        if not os.path.exists(p): continue
        with open(p) as f:
            for line in f:
                if line.startswith("S\t"):
                    cols = line.strip().split("\t")
                    if len(cols) >= 3 and cols[2] != "*":
                        seqs.append((f"{os.path.basename(p)}_{cols[1]}", cols[2]))
    with open(out_fa, "w") as f:
        for n, s in seqs:
            f.write(f">{n}\n{s}\n")

def eval_real(fa, ref_gz=None, yak_db=None, circ=None):
    recs = read_fasta(fa) if (fa and os.path.exists(fa)) else []
    lens = [len(s) for _, s in recs]
    tot = sum(lens)
    res = {"n_contigs": len(recs), "total_len": tot, "n50": calc_nx(lens, tot, 0.5), "max_ctg": max(lens) if lens else 0, "aun": round(calc_aun(lens), 1)}
    if ref_gz and tot > 0:
        ref_fa = os.path.join(WORK, os.path.basename(ref_gz).replace(".gz", ""))
        if not os.path.exists(ref_fa):
            subprocess.run(f"gzip -dc {ref_gz} > {ref_fa}", shell=True, check=True)
        ev = evaluate(fa, ref_fa, circular_names=circ or [])
        res["ref_gf"] = ev["genome_fraction"]
        res["ref_nga50"] = ev["nga50"]
        res["ref_mis"] = ev["misassemblies"]
        res["ref_qv"] = ev["qv"]
        res["ref_circ"] = f"{ev['circular_closed']}/{ev['circular_expected']}"
    if yak_db and os.path.exists(yak_db) and tot > 0:
        p = subprocess.run(["yak", "qv", "-t", "8", "-p", yak_db, fa], capture_output=True, text=True)
        for line in p.stdout.splitlines():
            if line.startswith("QV\t"):
                cols = line.split("\t")
                res["yak_qv_raw"] = round(float(cols[1]), 2)
                res["yak_qv_adj"] = round(float(cols[2]), 2) if cols[2] != "inf" else float("inf")
    return res

# --- SUITE 1: 14 SYNTHETIC ---
print("\n--- SUITE 1: 14 ADVERSARIAL SYNTHETIC BENCHMARKS ---", flush=True)
syn_cases = [
    ("T1_hifi", f"{BASE_S}/T1_haploid_circular_repeats/reads_hifi.fq", None, f"{BASE_S}/T1_haploid_circular_repeats/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T1_ont", f"{BASE_S}/T1_haploid_circular_repeats/reads_ont.fq", None, f"{BASE_S}/T1_haploid_circular_repeats/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T1_illumina", f"{BASE_S}/T1_haploid_circular_repeats/reads_illumina_R1.fq", f"{BASE_S}/T1_haploid_circular_repeats/reads_illumina_R2.fq", f"{BASE_S}/T1_haploid_circular_repeats/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T2_lowcov_ont_dip", f"{BASE_S}/T2_lowcov_noisy_ont_diploid/reads_ont.fq", None, f"{BASE_S}/T2_lowcov_noisy_ont_diploid/truth.fa", []),
    ("T3_highhet_short_dip", f"{BASE_S}/T3_highhet_short_diploid/reads_illumina_R1.fq", f"{BASE_S}/T3_highhet_short_diploid/reads_illumina_R2.fq", f"{BASE_S}/T3_highhet_short_diploid/truth.fa", []),
    ("T4_tetraploid_hifi", f"{BASE_S}/T4_tetraploid_polyploid/reads_hifi.fq", None, f"{BASE_S}/T4_tetraploid_polyploid/truth.fa", []),
    ("T4_tetraploid_ont", f"{BASE_S}/T4_tetraploid_polyploid/reads_ont.fq", None, f"{BASE_S}/T4_tetraploid_polyploid/truth.fa", []),
    ("T5_unlabeled_3way", f"{BASE_S}/T5_unlabeled_3way_hybrid/reads_mixed_unlabeled.fq", None, f"{BASE_S}/T5_unlabeled_3way_hybrid/truth.fa", []),
    ("T6_uneven_plasmid", f"{BASE_S}/T6_uneven_oriC_GC_plasmid/reads_hifi.fq", None, f"{BASE_S}/T6_uneven_oriC_GC_plasmid/truth.fa", ["chr_circular", "plasmid_circular", "organelle_circular"]),
    ("T7_segdup_trisomy", f"{BASE_S}/T7_segdup_trisomy/reads_hifi.fq", None, f"{BASE_S}/T7_segdup_trisomy/truth.fa", []),
    ("T8_chimera_unlinked", f"{BASE_S}/T8_chimera_unlinked_repeat/reads_hifi.fq", None, f"{BASE_S}/T8_chimera_unlinked_repeat/truth.fa", []),
    ("T9_strand_sv", f"{BASE_S}/T9_strand_bias_and_large_sv/reads_hifi.fq", None, f"{BASE_S}/T9_strand_bias_and_large_sv/truth.fa", []),
]
syn_carina = {}
for name, r1, r2, tr, circ in syn_cases:
    rc, dt, rss, fa, st = run_carina(f"syn_{name}", r1, r2, threads=16)
    ev = evaluate(fa, tr, circular_names=circ) if rc == 0 else {"n_contigs": -1}
    syn_carina[name] = {"rc": rc, "wall_s": dt, "peak_rss_mb": rss, "regimes_M": st.get("regimes_M", 0), "mode": st.get("mode", ""), **ev}
    print(f"  {name:22s} | {dt:5.2f}s | {rss:6.1f}MB | ctgs={ev.get('n_contigs',0):3d} | GF={ev.get('genome_fraction',0):.3f} | NGA50={ev.get('nga50',0):6d} | dup={ev.get('dup_ratio',0):.2f} | mis={ev.get('misassemblies',0)} | QV={ev.get('qv',0):4.1f} | sw={ev.get('switch_error',0):.4f} | circ={ev.get('circular_closed',0)}/{len(circ)}", flush=True)

rc_n, dt_n, rss_n, fa_n, _ = run_carina("syn_T10_null", f"{BASE_S}/T10_null_and_invariance/reads_null_noise.fq", None, threads=16)
sz_n = os.path.getsize(fa_n)
syn_carina["T10_null_noise"] = {"rc": rc_n, "wall_s": dt_n, "peak_rss_mb": rss_n, "bytes": sz_n, "pass": (rc_n == 0 and sz_n == 0)}
rc_a, dt_a, _, fa_a, _ = run_carina("syn_T10_orig", f"{BASE_S}/T10_null_and_invariance/inv_orig.fq", None, threads=16)
rc_b, dt_b, _, fa_b, _ = run_carina("syn_T10_shuf", f"{BASE_S}/T10_null_and_invariance/inv_shuf_rc.fq", None, threads=4)
ha, hb = hashlib.sha256(open(fa_a, "rb").read()).hexdigest(), hashlib.sha256(open(fa_b, "rb").read()).hexdigest()
syn_carina["T10_order_invariance"] = {"rc": rc_a or rc_b, "wall_s": round(dt_a + dt_b, 2), "sha256_orig": ha, "sha256_shuf": hb, "bit_exact": (ha == hb)}
print(f"  T10_null={sz_n==0} ({sz_n}B) | T10_bit_exact_16t_vs_4t={ha==hb} ({ha[:12]})", flush=True)

inc_syn = json.load(open("/work/genome-asm/shootout/incumbents_stage1.json"))
with open(f"{OUT_BENCH}/synthetic_14_canaries.json", "w") as f:
    json.dump({"binary_sha256": BIN_SHA, "version": "0.2.0", "carina_v020": syn_carina, "incumbents": inc_syn}, f, indent=2)

# --- SUITE 2: ALL 6 REAL PUBLIC DEV GENOMES ---
print("\n--- SUITE 2: ALL 6 REAL PUBLIC DEV GENOMES ---", flush=True)
yak_r7 = f"{WORK}/r7_bsub_ill.yak"
subprocess.run(["yak", "count", "-k", "31", "-b", "26", "-t", "8", "-o", yak_r7,
                f"{BH_OLD}/reads/bsubtilis_illumina_R1.fastq.gz", f"{BH_OLD}/reads/bsubtilis_illumina_R2.fastq.gz"], check=True, stderr=subprocess.DEVNULL)

real_jobs = [
    ("R1_ecoli_hifi", f"{BASE_R}/reads/ecoli_hifi.fastq.gz", None, None, f"{INC_DIR}/ecoli_hifi.yak", []),
    ("R2_ecoli_ont_r10", f"{BASE_R}/reads/ecoli_cft073_ont_r10.fastq.gz", None, f"{BASE_R}/references/ecoli_cft073.fna.gz", None, ["NC_004431.1"]),
    ("R4_yeast_dip_hifi", f"{BASE_R}/reads/yeast_hifi.fastq.gz", None, None, f"{INC_DIR}/yeast_hifi.yak", []),
    ("R5_yeast_illumina", f"{BASE_R}/reads/yeast_illumina_R1.fastq.gz", f"{BASE_R}/reads/yeast_illumina_R2.fastq.gz", f"{BASE_R}/references/scerevisiae_s288c.fna.gz", f"{INC_DIR}/yeast_ill.yak", []),
    ("R6_bsubtilis_ont", f"{BH_OLD}/reads/bsubtilis_ont.fastq.gz", None, f"{BH_OLD}/references/bsubtilis_168.fna.gz", None, ["NC_000964.3"]),
    ("R7_bsubtilis_ill", f"{BH_OLD}/reads/bsubtilis_illumina_R1.fastq.gz", f"{BH_OLD}/reads/bsubtilis_illumina_R2.fastq.gz", f"{BH_OLD}/references/bsubtilis_168.fna.gz", yak_r7, ["NC_000964.3"]),
]
real_carina = []
for name, r1, r2, ref_gz, ydb, circ in real_jobs:
    rc, dt, rss, fa, st = run_carina(f"real_{name}", r1, r2, threads=32)
    ev = eval_real(fa, ref_gz=ref_gz, yak_db=ydb, circ=circ) if rc == 0 else {"n_contigs": 0, "total_len": 0}
    row = {"case": name, "tool": "carina", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, "n_circular_reported": st.get("n_circular", 0), "regimes_M": st.get("regimes_M", 0), **ev}
    real_carina.append(row)
    print(f"  {name:20s} | {dt:6.1f}s | {rss:7.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:8d} | GF={ev.get('ref_gf',0):.3f} | NGA50={ev.get('ref_nga50',0):7d} | mis={ev.get('ref_mis',0):2d} | refQV={ev.get('ref_qv',0):4.1f} | yakQV={ev.get('yak_qv_adj',0)}", flush=True)

inc_real = json.load(open(f"{OUT_BENCH}/real_dev_genomes.json")).get("incumbents", [])
with open(f"{OUT_BENCH}/real_dev_genomes.json", "w") as f:
    json.dump({"binary_sha256": BIN_SHA, "version": "0.2.0", "carina_v020": real_carina, "incumbents": inc_real}, f, indent=2)

# --- SUITE 3: 3 BRAND-NEW STRICTLY SEALED BLIND v0.3 REAL GENOMES (FIRST & ONLY LOOK!) ---
print("\n--- SUITE 3: 3 BRAND-NEW STRICTLY SEALED BLIND REAL GENOMES (ONE-SHOT!) ---", flush=True)
man = json.load(open(f"{BH_V03}/reads/manifest.json"))
blind_rows = []
def log_row(row):
    blind_rows.append(row)
    print(f"  {row['case']:18s} | {row['tool']:11s} | rc={row['rc']:2d} | {row['wall_s']:6.1f}s | {row['peak_rss_mb']:7.1f}MB | ctgs={row['n_contigs']:4d} | tot={row['total_len']/1e6:5.2f}Mb | N50={row['n50']:8d} | GF={row.get('ref_gf',0):.3f} | NGA50={row.get('ref_nga50',0):7d} | mis={row.get('ref_mis',0):2d} | refQV={row.get('ref_qv',0):4.1f} | yakQV={row.get('yak_qv_adj',0)}", flush=True)

if "B1_saureus_ill" in man:
    b1_r1, b1_r2 = f"{BH_V03}/reads/b_fresh_ill_R1.fastq.gz", f"{BH_V03}/reads/b_fresh_ill_R2.fastq.gz"
    yak_b1 = f"{WORK}/b1.yak"
    subprocess.run(["yak", "count", "-k", "31", "-b", "26", "-t", "8", "-o", yak_b1, b1_r1, b1_r2], check=True, stderr=subprocess.DEVNULL)
    rc, dt, rss, fa, _ = run_carina("b1_carina", b1_r1, b1_r2, threads=32)
    log_row({"case": "B1_saureus_ill", "accession": man["B1_saureus_ill"], "tool": "carina", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(fa, ref_gz=SREF, yak_db=yak_b1, circ=["CP000253.1"])})
    od = f"{WORK}/b1_mh"
    rc, dt, rss = run_wait4(["megahit", "-1", b1_r1, "-2", b1_r2, "-o", od, "-t", "32"], timeout=300)
    log_row({"case": "B1_saureus_ill", "accession": man["B1_saureus_ill"], "tool": "megahit", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(f"{od}/final.contigs.fa", ref_gz=SREF, yak_db=yak_b1, circ=["CP000253.1"])})

if "B2_saureus_ont" in man:
    b2_fq = f"{BH_V03}/reads/b_fresh_ont.fastq.gz"
    rc, dt, rss, fa, st = run_carina("b2_carina", b2_fq, None, threads=32)
    log_row({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "carina", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, "n_circular_reported": st.get("n_circular", 0), **eval_real(fa, ref_gz=SREF, circ=["CP000253.1"])})
    od = f"{WORK}/b2_fl"; os.makedirs(od)
    rc, dt, rss = run_wait4(["flye", "--nano-hq", b2_fq, "--out-dir", od, "--threads", "32"], timeout=600)
    log_row({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "flye", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(f"{od}/assembly.fasta", ref_gz=SREF, circ=["CP000253.1"])})
    od = f"{WORK}/b2_hf"; os.makedirs(od)
    rc, dt, rss = run_wait4(["hifiasm", "--ont", "-l0", "-t", "32", "-o", f"{od}/asm", b2_fq], timeout=600)
    hf_fa = f"{od}/asm.fa"
    gfas = [f"{od}/asm.bp.p_ctg.gfa"]
    if not os.path.exists(gfas[0]): gfas = [f"{od}/asm.p_ctg.gfa"]
    gfa_to_fasta(gfas, hf_fa)
    log_row({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "hifiasm_ont", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(hf_fa, ref_gz=SREF, circ=["CP000253.1"])})

if "B3_ecoli_hifi" in man:
    b3_fq = f"{BH_V03}/reads/b_fresh_hifi.fastq.gz"
    yak_b3 = f"{WORK}/b3.yak"
    subprocess.run(["yak", "count", "-k", "31", "-b", "26", "-t", "8", "-o", yak_b3, b3_fq], check=True, stderr=subprocess.DEVNULL)
    rc, dt, rss, fa, st = run_carina("b3_carina", b3_fq, None, threads=32)
    log_row({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "carina", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, "n_circular_reported": st.get("n_circular", 0), **eval_real(fa, yak_db=yak_b3)})
    od = f"{WORK}/b3_hf"; os.makedirs(od)
    rc, dt, rss = run_wait4(["hifiasm", "-l0", "-t", "32", "-o", f"{od}/asm", b3_fq], timeout=600)
    hf_fa = f"{od}/asm.fa"
    gfas = [f"{od}/asm.bp.p_ctg.gfa"]
    if not os.path.exists(gfas[0]): gfas = [f"{od}/asm.p_ctg.gfa"]
    gfa_to_fasta(gfas, hf_fa)
    log_row({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "hifiasm", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(hf_fa, yak_db=yak_b3)})
    od = f"{WORK}/b3_fl"; os.makedirs(od)
    rc, dt, rss = run_wait4(["flye", "--pacbio-hifi", b3_fq, "--out-dir", od, "--threads", "32"], timeout=600)
    log_row({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "flye", "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **eval_real(f"{od}/assembly.fasta", yak_db=yak_b3)})

with open(f"{OUT_BENCH}/blind_holdout_genomes.json", "w") as f:
    json.dump({"binary_sha256": BIN_SHA, "version": "0.2.0", "runs": blind_rows}, f, indent=2)

os.makedirs(f"{BASE_R}/results_v02_final_lock", exist_ok=True)
for fn in ["synthetic_14_canaries.json", "real_dev_genomes.json", "blind_holdout_genomes.json", "gpu_bethe_parity.json"]:
    shutil.copy2(f"{OUT_BENCH}/{fn}", f"{BASE_R}/results_v02_final_lock/{fn}")
subprocess.run(["sync", "/shared"], check=False)
print("\nALL FINAL FROZEN ZERO-CREEP CARINA v0.2.0 BENCHMARKS COMPLETE & SYNCED!", flush=True)
