#!/usr/bin/env python3
"""
UC26WC1 Calibrated Black-Box Local OJ Evaluator (work/local_oj.py)
=================================================================
Calibrated against 4 verified Live Online OJ submissions
(v22_paubf=2,351,484, v23_s50_par=2,179,664, v24_s50_du=2,196,369, v25_s50_tri=2,195,818)
and all 37 official organizer files (publish.in + publish_20261125/01..36.in).

Fixes ALL 5 causes of fake local gains failing on Online OJ:
  1. Exact 12-case Online OJ distribution: {648, 1296, 1944, 3888} x {1/2, 2/3, 3/4},
     strictly rw=7 (R4/R1/R0), H=[P|I_M], B=500, exact 16-QAM Log-MAP AWGN.
     (All36 R2/R3/R5/R6 non-OJ regimes are strictly quarantined under --ood.)
  2. Exact Official Topology & Calibrated SNRs: c4 calibrated to official publish_20261125
     (R4~79, R1~11, R0~3), per-case SNRs calibrated across v22p/v23p/v24/v25 (<0.5% err).
  3. 100% Black-Box compiled binary execution (-O2 -std=c++17 -Wall -Wextra -Werror) via
     stdin/stdout (zero C++ simulator drift in NLL / PRNG / rcap sqrt / AVX2 FMA).
  4. Mandatory Multi-Gate Generalization Suite (run by default):
     - REAL_S0..S3 (4x B=500 = 24,000 CWs): primary calibrated OJ-12 + honest P(Live_1Suite > 0)
     - LO_S4 (-0.20 dB) & HI_S5 (+0.35 dB): SNR-band robustness (catches narrow-SNR overfit)
     - Official19_rw7 + publish.in: all 20 real organizer rw=7 files (0% OOD contamination!)
     - Untouched-regime collateral regression detector (R1 / R0 t-test guard)
  5. Accurate uncontended single-threaded Live-OJ wall-time predictor (--time), SSE2 parity
     (--sse2), extreme-graph edge suite (--edge), and full cross-topology checks (--full).

Usage:
  python work/local_oj.py solution.cpp --vs v24_s50_du
  python work/local_oj.py solution.cpp --vs v24_s50_du --full --time --sse2 --edge --ood
  python work/local_oj.py backups/solution_v24_s50_du_backup.cpp --save-baseline v24_s50_du --full --time --ood
  python work/local_oj.py --calibration-report
"""

import argparse
import json
import math
import re
import statistics
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

WORK = Path(__file__).resolve().parent
ROOT = WORK if (WORK / "publish.in").exists() else WORK.parent
GEN_SRC = WORK / "oj_gen.cpp"
GEN_EXE = WORK / "oj_gen.exe"
BASELINES_JSON = WORK / "oj_baselines.json"

# Exact verified Live Online OJ scorecards
LIVE_OJ = {
    "v22_paubf": {
        "scores": [184665, 188297, 187439, 210417, 190308, 185355, 218026, 193686, 186251, 227459, 193133, 186448],
        "ms":     [77794, 76991, 45695, 80654, 78076, 61612, 81233, 76806, 61539, 87203, 78276, 70654],
    },
    "v23_s50_par": {
        "scores": [151115, 183161, 185515, 173362, 187033, 184533, 172855, 189145, 185604, 194501, 187468, 185372],
        "ms":     [1355, 1076, 888, 2310, 2077, 1744, 4062, 3127, 2630, 7059, 6389, 5326],
    },
    "v24_s50_du": {
        "scores": [151071, 182903, 185272, 178717, 186286, 184440, 176839, 188978, 185758, 202387, 188302, 185416],
        "ms":     [1440, 1192, 916, 3000, 2481, 1807, 4374, 3742, 2718, 9092, 7593, 5502],
    },
    "v25_s50_tri": {
        "scores": [148968, 182605, 185285, 179295, 186286, 184359, 179716, 188978, 185694, 201030, 188302, 185300],
        "ms":     [1290, 1210, 928, 3314, 2495, 1832, 5011, 3745, 2737, 10167, 7603, 5540],
    },
    "v26_s50_ising2b": {
        "scores": [158802, 181410, 185259, 187365, 186374, 184446, 186571, 189967, 185758, 221497, 188701, 185414],
        "ms":     [2045, 1392, 1043, 4229, 2878, 2057, 6162, 4359, 3095, 12801, 8797, 6245],
    },
}

# Calibrated 12-case Online OJ specifications (exact B=500, rw=7, calibrated across v22p/v23p/v24/v25)
# Columns: (case_id, N, K, rw, snr_db, regime_tag)
OJ12_SPECS = [
    ( 1,  648,  324, 7,  5.98, "R4_T0"),
    ( 2,  648,  432, 7,  8.98, "R1_T0"),
    ( 3,  648,  486, 7, 10.48, "R0_T0"),
    ( 4, 1296,  648, 7,  6.06, "R4_T1"),
    ( 5, 1296,  864, 7,  9.01, "R1_T1"),
    ( 6, 1296,  972, 7, 10.48, "R0_T1"),
    ( 7, 1944,  972, 7,  5.99, "R4_T2"),
    ( 8, 1944, 1296, 7,  9.03, "R1_T2"),
    ( 9, 1944, 1458, 7, 10.50, "R0_T2"),
    (10, 3888, 1944, 7,  5.98, "R4_T3"),
    (11, 3888, 2592, 7,  9.02, "R1_T3"),
    (12, 3888, 2916, 7, 10.50, "R0_T3"),
]

# Official publish_20261125 files that are strictly rw=7 (matching Online OJ-12 regimes R4/R1/R0!)
# (file_id, regime)
OFFICIAL_RW7_FILES = [
    (10, "R4"), (19, "R4"),
    ( 2, "R1"), (11, "R1"), (14, "R1"), (17, "R1"), (35, "R1"),
    ( 3, "R0"), ( 6, "R0"), ( 9, "R0"), (12, "R0"), (15, "R0"), (18, "R0"),
    (21, "R0"), (24, "R0"), (27, "R0"), (30, "R0"), (33, "R0"), (36, "R0"),
]

# Primary 4 calibrated REAL suites (mode=1, c4=79/11/3, B=500 -> 24,000 CWs)
PRIMARY_SUITES = [
    {"name": "REAL_S0", "mode": 1, "snr_shift":  0.00, "seed_base": 810000},
    {"name": "REAL_S1", "mode": 1, "snr_shift":  0.00, "seed_base": 820000},
    {"name": "REAL_S2", "mode": 1, "snr_shift":  0.00, "seed_base": 830000},
    {"name": "REAL_S3", "mode": 1, "snr_shift":  0.00, "seed_base": 840000},
]

# Mandatory SNR-band generalization stress suites (always run!)
STRESS_SUITES = [
    {"name": "LO_S4",   "mode": 1, "snr_shift": -0.20, "seed_base": 850000},
    {"name": "HI_S5",   "mode": 1, "snr_shift": +0.35, "seed_base": 860000},
]

# Extra cross-topology suites (--full)
EXTRA_SUITES = [
    {"name": "G6_S6",   "mode": 2, "snr_shift":  0.00, "seed_base": 870000},
    {"name": "STD_S7",  "mode": 0, "snr_shift":  0.00, "seed_base": 880000},
]

FORBIDDEN_REGEXES = [
    r"\batanh\b", r"\basinh\b", r"\bacosh\b", r"0\.5\s*\*\s*log",
    r"\bpam4\b", r"\binvert_pam4\b", r"\bM_F\b", r"\bbitflip\b",
    r"\bminsum\b", r"\bmin_sum\b", r"\bbp_decode\b", r"\bv2c\b",
    r"\bc2v\b", r"#pragma\s+omp",
]


def norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def ensure_generator():
    if not GEN_EXE.exists() or GEN_SRC.stat().st_mtime > GEN_EXE.stat().st_mtime:
        print(f"[BUILD] Compiling {GEN_SRC.name} -> {GEN_EXE.name} ...")
        subprocess.run(["g++", "-O2", "-std=c++17", str(GEN_SRC), "-o", str(GEN_EXE)], check=True)


def compliance_check(src_path: Path):
    txt = src_path.read_text(encoding="utf-8")
    sz = src_path.stat().st_size
    issues = []
    if sz >= 512 * 1024:
        issues.append(f"size {sz} >= 512 KiB")
    for pat in FORBIDDEN_REGEXES:
        if re.search(pat, txt):
            issues.append(f"forbidden pattern: {pat}")
    for req in ["(void)snr;", "STEPS = 50", "cur_ntraj = 6"]:
        if req not in txt:
            issues.append(f"missing required token: {req}")
    return sz, issues


def compile_candidate(src_path: Path, out_exe: Path, force_sse2: bool = False):
    cmd = ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror"]
    if force_sse2:
        cmd.append("-DFORCE_SSE2")
    cmd.extend([str(src_path), "-o", str(out_exe)])
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        print(f"[COMPILE FAIL] {' '.join(cmd)}\n{p.stderr}", file=sys.stderr)
        sys.exit(1)


def score_output(stdout_bytes: bytes, gt_bytes: bytes, B: int, K: int, N: int):
    lines = stdout_bytes.decode("ascii").strip().splitlines()
    if len(lines) != B:
        raise RuntimeError(f"Expected {B} output lines, got {len(lines)}")
    ek = 0
    en = 0
    for b in range(B):
        toks = lines[b].split()
        if len(toks) != N:
            raise RuntimeError(f"Row {b}: expected {N} bits, got {len(toks)}")
        base = b * N
        for i in range(K):
            if (1 if toks[i] == "1" else 0) != gt_bytes[base + i]:
                ek += 1
        for i in range(K, N):
            if (1 if toks[i] == "1" else 0) != gt_bytes[base + i]:
                en += 1
    en += ek
    ber_k = max(ek / float(B * K), 1e-10)
    ber_n = max(en / float(B * N), 1e-10)
    oj_k = int(math.floor(-100000.0 * math.log10(ber_k)))
    oj_n = int(math.floor(-100000.0 * math.log10(ber_n)))
    return oj_k, oj_n, ek, en


def run_single_case(args):
    exe_path, suite, spec, B, tmp_dir = args
    cid, N, K, rw, base_snr, tag = spec
    snr = base_snr + suite["snr_shift"]
    seed = suite["seed_base"] + cid * 193
    in_p = tmp_dir / f"{suite['name']}_{cid:02d}.in"
    gt_p = tmp_dir / f"{suite['name']}_{cid:02d}.gt"
    r = subprocess.run(
        [str(GEN_EXE), str(suite["mode"]), str(N), str(K), str(rw), str(B), f"{snr:.3f}", str(seed), str(in_p), str(gt_p)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True,
    )
    c4 = int(r.stdout.strip().split("=")[1])
    data = in_p.read_bytes()
    gt = gt_p.read_bytes()
    in_p.unlink(missing_ok=True)
    gt_p.unlink(missing_ok=True)

    t0 = time.perf_counter()
    p = subprocess.run([str(exe_path)], input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    dt = time.perf_counter() - t0
    oj_k, oj_n, ek, en = score_output(p.stdout, gt, B, K, N)
    return suite["name"], cid, {"oj_k": oj_k, "oj_n": oj_n, "ek": ek, "en": en, "c4": c4, "sec": dt}


def eval_suites(exe_path: Path, suites, B: int, workers: int, tmp_dir: Path):
    jobs = [(exe_path, s, sp, B, tmp_dir) for s in suites for sp in OJ12_SPECS]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        res = list(ex.map(run_single_case, jobs))
    out = {s["name"]: {} for s in suites}
    for sname, cid, rec in res:
        out[sname][str(cid)] = rec
    return out


def eval_official_rw7(exe_path: Path, workers: int):
    """Evaluate all 20 real organizer rw=7 files: publish.in (B=500) + 19 rw=7 publish_20261125 files."""
    pub_in = ROOT / "publish.in"
    pub_ans = ROOT / "publish.ans"
    lines = pub_in.read_text().splitlines()
    N, K, B = map(int, lines[0].split()[:3])
    gt_pub = bytearray()
    for ln in pub_ans.read_text().strip().splitlines():
        gt_pub.extend(1 if x == "1" else 0 for x in ln.split())
    t0 = time.perf_counter()
    p = subprocess.run([str(exe_path)], input=pub_in.read_bytes(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    pub_sec = time.perf_counter() - t0
    pub_k, pub_n, _, _ = score_output(p.stdout, bytes(gt_pub), B, K, N)

    def run_f(item):
        fid, reg = item
        in_f = ROOT / "publish_20261125" / f"{fid:02d}.in"
        an_f = ROOT / "publish_20261125" / f"{fid:02d}.a"
        hdr = in_f.read_text().splitlines()[0].split()
        Ni, Ki, Bi = int(hdr[0]), int(hdr[1]), int(hdr[2])
        gt_b = bytearray()
        for ln in an_f.read_text().strip().splitlines():
            gt_b.extend(1 if x == "1" else 0 for x in ln.split())
        pr = subprocess.run([str(exe_path)], input=in_f.read_bytes(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
        ok, on, _, _ = score_output(pr.stdout, bytes(gt_b), Bi, Ki, Ni)
        return str(fid), reg, ok, on

    with ThreadPoolExecutor(max_workers=workers) as ex:
        fres = list(ex.map(run_f, OFFICIAL_RW7_FILES))

    files = {}
    by_reg = {"R4": 0, "R1": 0, "R0": 0}
    for fid, reg, ok, on in fres:
        files[fid] = {"reg": reg, "oj_k": ok, "oj_n": on}
        by_reg[reg] += ok
    return {
        "publish_k": pub_k, "publish_n": pub_n, "publish_sec": round(pub_sec, 3),
        "rw7_total_k": sum(by_reg.values()),
        "rw7_by_reg": by_reg,
        "files": files,
    }


def eval_ood_all36(exe_path: Path, workers: int):
    """Separate OOD guardrail: all 36 files of publish_20261125 (includes non-OJ R2/R3/R5/R6)."""
    rw7_ids = {f[0] for f in OFFICIAL_RW7_FILES}
    def run_a36(i):
        in_f = ROOT / "publish_20261125" / f"{i:02d}.in"
        an_f = ROOT / "publish_20261125" / f"{i:02d}.a"
        hdr = in_f.read_text().splitlines()[0].split()
        Ni, Ki, Bi = int(hdr[0]), int(hdr[1]), int(hdr[2])
        gt_b = bytearray()
        for ln in an_f.read_text().strip().splitlines():
            gt_b.extend(1 if x == "1" else 0 for x in ln.split())
        pr = subprocess.run([str(exe_path)], input=in_f.read_bytes(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
        ok, on, _, _ = score_output(pr.stdout, bytes(gt_b), Bi, Ki, Ni)
        return i, ok, on

    with ThreadPoolExecutor(max_workers=workers) as ex:
        res = list(ex.map(run_a36, range(1, 37)))
    a36_k = sum(x[1] for x in res)
    a36_n = sum(x[2] for x in res)
    non_oj_k = sum(x[1] for x in res if x[0] not in rw7_ids)
    return {"all36_k": a36_k, "all36_n": a36_n, "non_oj17_k": non_oj_k}


def eval_edge_cases(exe_path: Path, tmp_dir: Path):
    """Fast 5-case structural & batch-independence sanity suite."""
    ok_all = True
    # 1. Sample 1 from problem statement
    sample_in = (
        "14 7 1 6.0\n"
        "0 1 1 1 1 1 1 1 0 0 0 0 0 0\n"
        "1 0 1 1 1 1 1 0 1 0 0 0 0 0\n"
        "1 1 0 1 1 1 1 0 0 1 0 0 0 0\n"
        "1 1 1 0 1 1 1 0 0 0 1 0 0 0\n"
        "1 1 1 1 0 1 1 0 0 0 0 1 0 0\n"
        "1 1 1 1 1 0 1 0 0 0 0 0 1 0\n"
        "1 1 1 1 1 1 0 0 0 0 0 0 0 1\n"
        "-1.0 -1.0 -1.0 -1.0 -1.0 -1.0 -1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.0\n"
        + ("0 " * 13 + "0\n") * 7
    ).encode("ascii")
    p = subprocess.run([str(exe_path)], input=sample_in, stdout=subprocess.PIPE, check=True)
    s1_ok = (p.stdout.decode().strip() == "1 1 1 1 1 1 1 0 0 0 0 0 0 0")
    ok_all = ok_all and s1_ok

    # 2. Zero-leaf regular graph (N=60, K=30)
    zlines = ["60 30 8 8.0"]
    for m in range(30):
        row = ["0"] * 60
        for c in {(2*m)%60, (2*m+1)%60, (2*m+5)%60, (2*m+17)%60}: row[c] = "1"
        zlines.append(" ".join(row))
    for _ in range(8): zlines.append(" ".join(["6.0"] * 60))
    for _ in range(30): zlines.append(" ".join(["0"] * 60))
    p = subprocess.run([str(exe_path)], input=("\n".join(zlines)+"\n").encode(), stdout=subprocess.PIPE, check=True)
    z_ok = all(all(x == "0" for x in ln.split()) for ln in p.stdout.decode().strip().splitlines())
    ok_all = ok_all and z_ok

    # 3. High-degree rw=25 & odd B=11
    hlines = ["80 50 11 10.0"]
    for m in range(30):
        row = ["0"] * 80
        for t in range(25): row[(m*3 + t) % 80] = "1"
        hlines.append(" ".join(row))
    for _ in range(11): hlines.append(" ".join(["7.0"] * 80))
    for _ in range(50): hlines.append(" ".join(["0"] * 80))
    p = subprocess.run([str(exe_path)], input=("\n".join(hlines)+"\n").encode(), stdout=subprocess.PIPE, check=True)
    h_ok = (len(p.stdout.decode().strip().splitlines()) == 11) and all(all(x == "0" for x in ln.split()) for ln in p.stdout.decode().strip().splitlines())
    ok_all = ok_all and h_ok

    # 4. n_int=0 & isolated vdeg=0
    ilines = ["10 7 5 10.0", "1 1 0 0 0 0 0 0 0 0", "0 0 1 1 0 0 0 0 0 0", "0 0 0 0 1 1 0 0 0 0"]
    for _ in range(5): ilines.append(" ".join(["8.0"] * 10))
    for _ in range(7): ilines.append(" ".join(["0"] * 10))
    p = subprocess.run([str(exe_path)], input=("\n".join(ilines)+"\n").encode(), stdout=subprocess.PIPE, check=True)
    i_ok = all(all(x == "0" for x in ln.split()) for ln in p.stdout.decode().strip().splitlines())
    ok_all = ok_all and i_ok

    # 5. Bit-exact codeword-0 independence across B in {1, 2, 3, 5, 7, 9}
    in9, gt9 = tmp_dir / "edge9.in", tmp_dir / "edge9.gt"
    subprocess.run([str(GEN_EXE), "1", "648", "324", "7", "9", "6.000", "987654321", str(in9), str(gt9)], stdout=subprocess.PIPE, check=True)
    all_lines = in9.read_text().splitlines()
    in9.unlink(missing_ok=True); gt9.unlink(missing_ok=True)
    H_lines = all_lines[1:325]
    L_lines = all_lines[325:334]
    G_lines = all_lines[334:]
    ref_cw0 = None
    ind_ok = True
    for bsz in [1, 2, 3, 5, 7, 9]:
        payload = ("\n".join([f"648 324 {bsz} 6.0000"] + H_lines + L_lines[:bsz] + G_lines) + "\n").encode("ascii")
        pr = subprocess.run([str(exe_path)], input=payload, stdout=subprocess.PIPE, check=True)
        out_rows = pr.stdout.decode().strip().splitlines()
        if len(out_rows) != bsz: ind_ok = False
        if ref_cw0 is None: ref_cw0 = out_rows[0]
        elif out_rows[0] != ref_cw0: ind_ok = False
    ok_all = ok_all and ind_ok
    return {"all_pass": ok_all, "sample1": s1_ok, "zero_leaf": z_ok, "high_deg": h_ok, "isolated": i_ok, "cw_indep": ind_ok}


def eval_single_thread_timing(exe_path: Path, tmp_dir: Path):
    suite = PRIMARY_SUITES[0]
    times = []
    for sp in OJ12_SPECS:
        _, _, rec = run_single_case((exe_path, suite, sp, 500, tmp_dir))
        times.append(round(rec["sec"], 3))
    return times


def load_baselines():
    if BASELINES_JSON.exists():
        return json.loads(BASELINES_JSON.read_text(encoding="utf-8"))
    return {}


def save_baselines(data):
    BASELINES_JSON.write_text(json.dumps(data, indent=2), encoding="utf-8")


def suite_total(sdict, key="oj_k"):
    return sum(sdict[str(c)][key] for c in range(1, 13))


def regime_total(sdict, mod3, key="oj_k"):
    return sum(sdict[str(c)][key] for c in range(1, 13) if (c - 1) % 3 == mod3)


def print_report(label, res_suites, off_rw7, base_name, base_data, ood=None, st_times=None, base_times=None, compliance_issues=0):
    prim_names = [s["name"] for s in PRIMARY_SUITES]
    stress_names = [s["name"] for s in STRESS_SUITES if s["name"] in res_suites]
    extra_names = [s["name"] for s in EXTRA_SUITES if s["name"] in res_suites]

    print(f"\n==================== CALIBRATED LOCAL OJ-12 REPORT: {label} ====================")
    prim_k = [suite_total(res_suites[n], "oj_k") for n in prim_names]
    prim_n = [suite_total(res_suites[n], "oj_n") for n in prim_names]
    for n, sk, sn in zip(prim_names, prim_k, prim_n):
        line = f"  {n:8s} (B=500): InfoK={sk:9,d} | AllN={sn:9,d}"
        if base_data and n in base_data.get("suites", {}):
            bk = suite_total(base_data["suites"][n], "oj_k")
            bn = suite_total(base_data["suites"][n], "oj_n")
            line += f" | vs {base_name}: dK={sk - bk:+7,d} dN={sn - bn:+7,d}"
        print(line)

    mean_k = statistics.mean(prim_k)
    mean_n = statistics.mean(prim_n)
    print(f"  >> 4-SUITE REAL MEAN : InfoK={mean_k:9,.0f} | AllN={mean_n:9,.0f}")

    for n in stress_names + extra_names:
        sk = suite_total(res_suites[n], "oj_k")
        sn = suite_total(res_suites[n], "oj_n")
        tag = "SNR-BAND" if n in stress_names else "TOPO-EXT"
        line = f"  {n:8s} ({tag}): InfoK={sk:9,d} | AllN={sn:9,d}"
        if base_data and n in base_data.get("suites", {}):
            bk = suite_total(base_data["suites"][n], "oj_k")
            bn = suite_total(base_data["suites"][n], "oj_n")
            r4d = regime_total(res_suites[n], 0) - regime_total(base_data["suites"][n], 0)
            line += f" | vs {base_name}: dK={sk - bk:+7,d} (R4={r4d:+6,d}) dN={sn - bn:+7,d}"
        print(line)

    # Mandatory Official rw=7 Organizer Anchor (publish.in + 19 rw=7 publish_20261125 files)
    if off_rw7:
        line = (
            f"  OFF19_RW7 (ORG)  : Total={off_rw7['rw7_total_k']:9,d} "
            f"(R4={off_rw7['rw7_by_reg']['R4']:,d} R1={off_rw7['rw7_by_reg']['R1']:,d} R0={off_rw7['rw7_by_reg']['R0']:,d}) "
            f"| publish.in={off_rw7['publish_k']:,d}"
        )
        if base_data and base_data.get("off_rw7"):
            bo = base_data["off_rw7"]
            drw7 = off_rw7["rw7_total_k"] - bo["rw7_total_k"]
            dr4o = off_rw7["rw7_by_reg"]["R4"] - bo["rw7_by_reg"]["R4"]
            dr1o = off_rw7["rw7_by_reg"]["R1"] - bo["rw7_by_reg"]["R1"]
            dr0o = off_rw7["rw7_by_reg"]["R0"] - bo["rw7_by_reg"]["R0"]
            dpub = off_rw7["publish_k"] - bo["publish_k"]
            line += f"\n                     vs {base_name}: dOff19={drw7:+7,d} (R4={dr4o:+6,d} R1={dr1o:+6,d} R0={dr0o:+6,d}) | dPub={dpub:+5,d}"
        print(line)

    if base_data and all(n in base_data.get("suites", {}) for n in prim_names):
        b_suites = base_data["suites"]
        dks = [suite_total(res_suites[n], "oj_k") - suite_total(b_suites[n], "oj_k") for n in prim_names]
        dns = [suite_total(res_suites[n], "oj_n") - suite_total(b_suites[n], "oj_n") for n in prim_names]
        mk = statistics.mean(dks)
        mn = statistics.mean(dns)
        sd_1 = statistics.stdev(dks) if len(dks) > 1 else 0.0
        se_k = sd_1 / math.sqrt(len(dks))
        t_k = (mk / se_k) if se_k > 1e-6 else (99.0 if mk > 0 else (-99.0 if mk < 0 else 0.0))
        wins = sum(1 for d in dks if d > 0)

        # Conservative single-suite Live OJ prediction (empirical 1-suite R4 floor sigma >= 3,200 when R4 changes)
        r4_dks = [regime_total(res_suites[n], 0) - regime_total(b_suites[n], 0) for n in prim_names]
        r1_dks = [regime_total(res_suites[n], 1) - regime_total(b_suites[n], 1) for n in prim_names]
        r0_dks = [regime_total(res_suites[n], 2) - regime_total(b_suites[n], 2) for n in prim_names]
        dr4, dr1, dr0 = statistics.mean(r4_dks), statistics.mean(r1_dks), statistics.mean(r0_dks)
        se_r1 = statistics.stdev(r1_dks) / math.sqrt(4) if len(r1_dks) > 1 else 0.0
        se_r0 = statistics.stdev(r0_dks) / math.sqrt(4) if len(r0_dks) > 1 else 0.0
        t_r1 = (dr1 / se_r1) if se_r1 > 1e-6 else 0.0
        t_r0 = (dr0 / se_r0) if se_r0 > 1e-6 else 0.0

        r4_changed = any(abs(x) > 50 for x in r4_dks)
        sigma_live = max(sd_1, 3200.0 if r4_changed else 800.0)
        p_live_pos = norm_cdf(mk / sigma_live) if sigma_live > 1 else (1.0 if mk > 0 else 0.0)
        pi_lo, pi_hi = mk - 1.96 * sigma_live, mk + 1.96 * sigma_live

        print(f"\n  --- PAIRED COMPARISON vs {base_name} (4x B=500 = 24,000 CWs) ---")
        print(f"  REAL MEAN dK = {mk:+8,.0f} +/- {se_k:5,.0f} (t = {t_k:+5.2f}, Won = {wins}/4, min = {min(dks):+,d})")
        print(f"  REAL MEAN dN = {mn:+8,.0f} | Regime: R4={dr4:+7,.0f} | R1={dr1:+6,.0f} (t={t_r1:+4.1f}) | R0={dr0:+6,.0f} (t={t_r0:+4.1f})")
        print(f"  LIVE 1-SUITE PREDICTION: P(Live > 0) = {p_live_pos*100:5.1f}% | 95% PI = [{pi_lo:+8,.0f}, {pi_hi:+8,.0f}] (sigma_1={sigma_live:,.0f})")

        print("  Per-Case 4-Suite REAL Mean (vs LO_S4 & HI_S5):")
        lo_hi_r4_min = 0
        for cid, N, K, rw, snr, tag in OJ12_SPECS:
            ck = statistics.mean(res_suites[n][str(cid)]["oj_k"] for n in prim_names)
            cdks = [res_suites[n][str(cid)]["oj_k"] - b_suites[n][str(cid)]["oj_k"] for n in prim_names]
            cm = statistics.mean(cdks)
            cse = statistics.stdev(cdks) / math.sqrt(len(cdks)) if len(cdks) > 1 else 0.0
            ct = (cm / cse) if cse > 1e-6 else (0.0 if cm == 0 else (9.9 if cm > 0 else -9.9))
            cw = sum(1 for d in cdks if d > 0)
            live_ref = LIVE_OJ["v24_s50_du"]["scores"][cid - 1]
            ext = ""
            if "LO_S4" in res_suites and "LO_S4" in b_suites and "HI_S5" in res_suites and "HI_S5" in b_suites:
                d_lo = res_suites["LO_S4"][str(cid)]["oj_k"] - b_suites["LO_S4"][str(cid)]["oj_k"]
                d_hi = res_suites["HI_S5"][str(cid)]["oj_k"] - b_suites["HI_S5"][str(cid)]["oj_k"]
                ext = f" | LO={d_lo:+6,d} HI={d_hi:+6,d}"
                if (cid - 1) % 3 == 0:
                    lo_hi_r4_min = min(lo_hi_r4_min, d_lo, d_hi)
            print(f"    #{cid:02d} {tag:5s} (N={N:4d}): {ck:7,.0f} (Live24={live_ref:6d}) | dK={cm:+6,.0f} +/- {cse:4,.0f} (t={ct:+5.2f}, W={cw}/4){ext}")

        # === STRICT 5-GATE ANTI-OVERFITTING PROMOTION VERDICT ===
        fails = []
        g1_ok = (mk >= 3000 and t_k >= 2.50 and wins == 4 and min(dks) >= 1000 and p_live_pos >= 0.85)
        if not g1_ok:
            fails.append(f"G1_REAL(dK={mk:+.0f}, t={t_k:+.2f}, W={wins}/4, P={p_live_pos*100:.0f}%)")

        g2_ok = True
        if all(n in res_suites and n in b_suites for n in ["LO_S4", "HI_S5"]):
            d_lo_tot = suite_total(res_suites["LO_S4"]) - suite_total(b_suites["LO_S4"])
            d_hi_tot = suite_total(res_suites["HI_S5"]) - suite_total(b_suites["HI_S5"])
            if d_lo_tot < -500 or d_hi_tot < -500 or (d_lo_tot + d_hi_tot) <= 0 or lo_hi_r4_min < -2000:
                g2_ok = False
                fails.append(f"G2_SNRBAND(LO={d_lo_tot:+,d}, HI={d_hi_tot:+,d}, minR4={lo_hi_r4_min:+,d})")

        g3_ok = True
        if off_rw7 and base_data.get("off_rw7"):
            bo = base_data["off_rw7"]
            drw7 = off_rw7["rw7_total_k"] - bo["rw7_total_k"]
            dpub = off_rw7["publish_k"] - bo["publish_k"]
            if drw7 < -1000 or dpub < -300:
                g3_ok = False
                fails.append(f"G3_OFF19_RW7(dOff19={drw7:+,d}, dPub={dpub:+,d})")

        g4_ok = True
        if (dr1 < -150 and t_r1 <= -2.0) or (dr0 < -150 and t_r0 <= -2.0):
            g4_ok = False
            fails.append(f"G4_COLLATERAL(R1={dr1:+.0f} t={t_r1:+.1f}, R0={dr0:+.0f} t={t_r0:+.1f})")

        g5_ok = (compliance_issues == 0)
        if not g5_ok:
            fails.append(f"G5_COMPLIANCE(issues={compliance_issues})")

        if g1_ok and g2_ok and g3_ok and g4_ok and g5_ok:
            verdict = "PROMOTE (Passes ALL 5 Gates: Proven Real OJ-12 + SNR-Band + Official rw=7 + Zero Collateral)"
        elif g1_ok and g2_ok and g3_ok and g4_ok and not g5_ok:
            verdict = f"COMPLIANCE BLOCKED (Passes all 4 performance gates; fix: {', '.join(fails)})"
        elif mk <= 0:
            verdict = f"REJECT (Net negative dK={mk:+,.0f} | Fails: {', '.join(fails)})"
        elif g1_ok and not (g2_ok and g3_ok and g4_ok):
            verdict = f"FRAGILE / OVERFIT — DO NOT SUBMIT (Passed narrow REAL but failed: {', '.join(fails)})"
        elif mk > 0 and t_k >= 2.0 and wins >= 3 and g2_ok and g3_ok and g4_ok:
            verdict = f"BORDERLINE (Small positive gain; high single-submit variance: {', '.join(fails)})"
        else:
            verdict = f"INCONCLUSIVE / REJECT (Not reliable for Online OJ | Fails: {', '.join(fails)})"
        print(f"\n  >>> VERDICT: {verdict}")

    if ood:
        print("\n  --- QUARANTINED OOD GUARDRAIL (All36 non-OJ R2/R3/R5/R6; 0% weight on OJ-12!) ---")
        line = f"  All36: InfoK={ood['all36_k']:,d} AllN={ood['all36_n']:,d} (Non-OJ 17 files={ood['non_oj17_k']:,d})"
        if base_data and base_data.get("ood"):
            bo = base_data["ood"]
            line += f" | dAll36={ood['all36_k']-bo['all36_k']:+,d} (dNonOJ17={ood['non_oj17_k']-bo['non_oj17_k']:+,d})"
        print(line)

    if st_times:
        print("\n  --- UNCONTENDED SINGLE-THREADED TIMING & LIVE-OJ PREDICTION (B=500) ---")
        max_est = 0.0
        v24_live_ms = LIVE_OJ["v24_s50_du"]["ms"]
        for i, t_loc in enumerate(st_times):
            if base_times and base_times[i] > 0:
                est_s = (v24_live_ms[i] / 1000.0) * (t_loc / base_times[i])
                max_est = max(max_est, est_s)
                print(f"    #{i+1:02d} {OJ12_SPECS[i][5]:5s}: local={t_loc:5.2f}s | ratio={t_loc/base_times[i]:.2f}x | est_LiveOJ={est_s:5.2f}s (< 120s)")
            else:
                print(f"    #{i+1:02d} {OJ12_SPECS[i][5]:5s}: local={t_loc:5.2f}s")
        if max_est > 0:
            print(f"  >> PEAK ESTIMATED LIVE OJ TIME: {max_est:.2f}s / 120.0s ({'PASS' if max_est < 105.0 else 'WARN'})")


def print_calibration_report():
    baselines = load_baselines()
    prim_names = [s["name"] for s in PRIMARY_SUITES]
    print("\n==================== LOCAL OJ vs LIVE ONLINE OJ CALIBRATION AUDIT ====================")
    tags = [k for k in ["v23_s50_par", "v24_s50_du", "v25_s50_tri"] if k in baselines]
    if len(tags) < 3:
        print("Missing one or more of v23_s50_par, v24_s50_du, v25_s50_tri in oj_baselines.json")
        return
    print("Case | Live23   Loc23 (err)  | Live24   Loc24 (err)  | Live 24-23 Loc 24-23 | Live 25-24 Loc 25-24 (LO / HI)")
    for cid in range(1, 13):
        l23 = LIVE_OJ["v23_s50_par"]["scores"][cid - 1]
        l24 = LIVE_OJ["v24_s50_du"]["scores"][cid - 1]
        l25 = LIVE_OJ["v25_s50_tri"]["scores"][cid - 1]
        m23 = statistics.mean(baselines["v23_s50_par"]["suites"][n][str(cid)]["oj_k"] for n in prim_names)
        m24 = statistics.mean(baselines["v24_s50_du"]["suites"][n][str(cid)]["oj_k"] for n in prim_names)
        m25 = statistics.mean(baselines["v25_s50_tri"]["suites"][n][str(cid)]["oj_k"] for n in prim_names)
        dlo = baselines["v25_s50_tri"]["suites"]["LO_S4"][str(cid)]["oj_k"] - baselines["v24_s50_du"]["suites"]["LO_S4"][str(cid)]["oj_k"]
        dhi = baselines["v25_s50_tri"]["suites"]["HI_S5"][str(cid)]["oj_k"] - baselines["v24_s50_du"]["suites"]["HI_S5"][str(cid)]["oj_k"]
        print(f"#{cid:02d}  | {l23:7d} {m23:7.0f} ({m23-l23:+5.0f}) | {l24:7d} {m24:7.0f} ({m24-l24:+5.0f}) |   {l24-l23:+7d}   {m24-m23:+7.0f} |   {l25-l24:+7d}   {m25-m24:+7.0f} ({dlo:+5d}/{dhi:+5d})")
    for a, b in [("v23_s50_par", "v24_s50_du"), ("v24_s50_du", "v25_s50_tri")]:
        print(f"\n--- Replay Transition: {a} -> {b} (Live OJ = {sum(LIVE_OJ[b]['scores']) - sum(LIVE_OJ[a]['scores']):+,d}) ---")
        print_report(
            b, baselines[b]["suites"], baselines[b].get("off_rw7"),
            a, baselines[a], ood=baselines[b].get("ood"),
            st_times=baselines[b].get("st_times"), base_times=baselines["v24_s50_du"].get("st_times"),
        )


def main():
    ap = argparse.ArgumentParser(description="UC26WC1 Calibrated Multi-Gate Black-Box Local OJ Evaluator")
    ap.add_argument("source", nargs="?", type=str, default="", help="Path to C++ solution file")
    ap.add_argument("--vs", type=str, default="v24_s50_du", help="Baseline name in work/oj_baselines.json")
    ap.add_argument("--save-baseline", type=str, default="", help="Save result to work/oj_baselines.json under this name")
    ap.add_argument("--full", action="store_true", help="Also run G6 (c4=0) and STD (c4~160) cross-topology suites")
    ap.add_argument("--ood", action="store_true", help="Also run quarantined All36 OOD guardrail")
    ap.add_argument("--sse2", action="store_true", help="Also compile & test -DFORCE_SSE2 parity on REAL_S0")
    ap.add_argument("--edge", action="store_true", help="Also run 5 structural & batch-independence edge cases")
    ap.add_argument("--time", action="store_true", help="Run uncontended single-threaded B=500 Live-OJ timing predictor")
    ap.add_argument("--workers", type=int, default=6, help="Parallel workers (default: 6)")
    ap.add_argument("--data-dir", type=str, default="", help="Directory containing publish.in, publish.ans, publish_20261125/ (default: auto-detect)")
    ap.add_argument("--calibration-report", action="store_true", help="Print full Local-vs-Live OJ alignment audit")
    args = ap.parse_args()

    global ROOT
    if args.data_dir:
        ROOT = Path(args.data_dir).resolve()

    if args.calibration_report:
        print_calibration_report()
        return

    if not args.source:
        ap.error("source path required unless --calibration-report is specified")

    src_path = Path(args.source).resolve()
    if not src_path.exists():
        print(f"File not found: {src_path}", file=sys.stderr)
        sys.exit(1)

    ensure_generator()
    sz, issues = compliance_check(src_path)
    print(f"[AUDIT] {src_path.name} | {sz:,d} bytes ({sz/1024:.2f} KiB / 512 KiB) | Issues: {len(issues)}")
    for iss in issues:
        print(f"  [WARN] {iss}")

    baselines = load_baselines()
    base_data = baselines.get(args.vs)
    v24_times = baselines.get("v24_s50_du", {}).get("st_times")

    suites = list(PRIMARY_SUITES) + list(STRESS_SUITES) + (list(EXTRA_SUITES) if args.full else [])
    with tempfile.TemporaryDirectory(prefix="oj_eval_", dir=str(WORK)) as td:
        tmp_dir = Path(td)
        exe_path = tmp_dir / "cand_avx2.exe"
        compile_candidate(src_path, exe_path, force_sse2=False)

        if args.edge:
            er = eval_edge_cases(exe_path, tmp_dir)
            print(f"[EDGE] {'PASS' if er['all_pass'] else 'FAIL'} | {er}")
            if not er["all_pass"]:
                sys.exit(1)

        has_official = (ROOT / "publish.in").exists() and (ROOT / "publish_20261125").is_dir()
        t0 = time.perf_counter()
        res_suites = eval_suites(exe_path, suites, B=500, workers=args.workers, tmp_dir=tmp_dir)
        off_rw7 = eval_official_rw7(exe_path, workers=args.workers) if has_official else None
        dt_eval = time.perf_counter() - t0
        off_msg = "+ 20 official rw=7 files " if has_official else "(official rw=7 skipped: data-dir not found) "
        print(f"[DONE] Evaluated {len(suites)} suites x 12 cases (B=500) {off_msg}in {dt_eval:.1f}s")

        ood = eval_ood_all36(exe_path, workers=args.workers) if (args.ood and has_official) else None
        st_times = eval_single_thread_timing(exe_path, tmp_dir) if args.time else None

        print_report(
            src_path.name, res_suites, off_rw7, args.vs, base_data,
            ood=ood, st_times=st_times, base_times=v24_times, compliance_issues=len(issues),
        )

        if args.sse2:
            sse_exe = tmp_dir / "cand_sse2.exe"
            compile_candidate(src_path, sse_exe, force_sse2=True)
            sse_res = eval_suites(sse_exe, [PRIMARY_SUITES[0]], B=500, workers=args.workers, tmp_dir=tmp_dir)
            s_avx = suite_total(res_suites["REAL_S0"], "oj_k")
            s_sse = suite_total(sse_res["REAL_S0"], "oj_k")
            print(f"\n  [SSE2 PARITY on REAL_S0] AVX2={s_avx:,d} | SSE2={s_sse:,d} (diff={s_sse - s_avx:+,d})")

        if args.save_baseline:
            baselines[args.save_baseline] = {
                "source": str(src_path),
                "suites": res_suites,
                "off_rw7": off_rw7,
                "ood": ood,
                "st_times": st_times,
            }
            save_baselines(baselines)
            print(f"\n[SAVED] Baseline '{args.save_baseline}' stored in {BASELINES_JSON}")


if __name__ == "__main__":
    main()
