#!/usr/bin/env python3
"""Pure-stdlib deterministic verifier for PC-5811 partial-result archive."""
import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def is_finite_tree(obj):
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return True
    if isinstance(obj, float):
        return math.isfinite(obj)
    if isinstance(obj, list):
        return all(is_finite_tree(x) for x in obj)
    if isinstance(obj, dict):
        return all(is_finite_tree(v) for v in obj.values())
    return False


def compute_lattice_shells(N, bmax=96):
    """Exact half-space mode counts and mean radius b_eff using octant symmetry."""
    cnt = [0] * (bmax + 2)
    rsum = [0.0] * (bmax + 2)
    half = N // 2
    # Full lattice coords a in (-half, half] (a==0 has mult 1, 0<|a|<half has mult 2, a==half has mult 1)
    # Wait: use exact (a, b, c) with c in [0, half], w = 1 if c in (0, half) else 2.
    # Exploit sign symmetry in a and b: a in [0, half], b in [0, half].
    mult_ab = [1] + [2] * (half - 1) + [1]
    r_lim_sq = half * half
    for cz in range(half + 1):
        wc = 1 if (cz == 0 or cz == half) else 2
        cz2 = cz * cz
        for bx in range(half + 1):
            wb = mult_ab[bx] * wc
            bz2 = cz2 + bx * bx
            if bz2 > r_lim_sq:
                break
            rem = r_lim_sq - bz2
            max_ax = int(math.sqrt(rem))
            while max_ax * max_ax > rem:
                max_ax -= 1
            while (max_ax + 1) * (max_ax + 1) <= rem:
                max_ax += 1
            for ax in range(max_ax + 1):
                r2 = bz2 + ax * ax
                if r2 == 0:
                    continue
                r = math.sqrt(r2)
                b = int(r + 0.5)  # lround for positive r (no exact half-integers since sqrt(int))
                # Check exact half-integer impossibility: (k+0.5)^2 = k^2+k+0.25 not integer.
                if b <= bmax:
                    w = mult_ab[ax] * wb
                    cnt[b] += w
                    rsum[b] += w * r
    b_eff = [0.0] + [rsum[b] / cnt[b] if cnt[b] > 0 else 0.0 for b in range(1, bmax + 1)]
    return cnt[: bmax + 1], b_eff


def verify_data_manifest():
    man = json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))
    for entry in man["files"]:
        p = DATA / entry["file"]
        if not p.is_file():
            raise ValueError(f"missing data file {entry['file']}")
        raw = p.read_bytes()
        if len(raw) != entry["bytes"] or sha256_bytes(raw) != entry["sha256"]:
            raise ValueError(f"compressed hash mismatch for {entry['file']}")
        if entry["file"].endswith(".gz"):
            dec = gzip.decompress(raw)
            if (
                len(dec) != entry["uncompressed_bytes"]
                or sha256_bytes(dec) != entry["uncompressed_sha256"]
            ):
                raise ValueError(f"uncompressed hash mismatch for {entry['file']}")
    return len(man["files"])


def verify_dataset(shards, summary, cnt, b_eff):
    if len(shards) != 8:
        raise ValueError(f"expected 8 shards, got {len(shards)}")
    max_dE = 0.0
    max_Px = 0.0
    max_parseval_rel = 0.0
    max_fT_rel = 0.0
    max_gh_t_err = 0.0
    max_Q_rel_err = 0.0

    # Paired bubble-center check across vw=0.25 (0..3) and vw=0.42 (4..7)
    for a in range(4):
        ba = shards[a]["bubbles"]
        bb = shards[a + 4]["bubbles"]
        if len(ba) != len(bb) or any(ba[k][:3] != bb[k][:3] for k in range(len(ba))):
            raise ValueError(f"bubble xyz pairing mismatch for shards {a} and {a+4}")

    for i, d in enumerate(shards):
        if not is_finite_tree(d):
            raise ValueError(f"shard {i}: non-finite value detected")
        if d["problem"] != "PC-5811" or not d["final"] or d["N"] != 192:
            raise ValueError(f"shard {i}: unexpected metadata")
        if abs(d["cs2"] - 1.0 / 3.0) > 1e-5 or abs(d["alpha"] - 0.08) > 1e-12:
            raise ValueError(f"shard {i}: unexpected EoS/alpha")
        if d["t_now"] + 1e-4 < d["t_end"]:
            raise ValueError(f"shard {i}: incomplete run t_now < t_end")
        ts = d["timeseries"]
        if len(ts) < 20:
            raise ValueError(f"shard {i}: too few timeseries rows")
        if ts[-1][1] != 0:
            raise ValueError(f"shard {i}: final fv != 0")

        # Energy conservation, momentum conservation, fv monotonicity
        E0 = ts[0][3]
        for j, row in enumerate(ts):
            dE = abs(row[3] - E0) / E0
            if dE > 1e-11:
                raise ValueError(f"shard {i} row {j}: energy drift {dE:.3e} > 1e-11")
            if dE > max_dE:
                max_dE = dE
            px = abs(row[4])
            if px > 1e-15:
                raise ValueError(f"shard {i} row {j}: momentum drift {px:.3e} > 1e-15")
            if px > max_Px:
                max_Px = px
            if j > 0 and row[1] > ts[j - 1][1] + 1e-12:
                raise ValueError(
                    f"shard {i} row {j}: fv non-monotone {ts[j-1][1]} -> {row[1]}"
                )

        # Snapshot Parseval identity & fT consistency
        ts_map = {r[0]: r for r in ts}
        for s in d["snapshots"]:
            if s["t"] not in ts_map:
                raise ValueError(f"shard {i}: snapshot t={s['t']} missing from timeseries")
            K_ts = ts_map[s["t"]][2]
            sum_q = sum(s["PL_q"]) + sum(s["PT_q"])
            sum_v = sum(s["PL_v"]) + sum(s["PT_v"])
            if sum_q > K_ts * (1.0 + 1e-6):
                raise ValueError(f"shard {i}: Parseval sum_q {sum_q} exceeds K {K_ts}")
            rel_K = abs(sum_q - K_ts) / max(K_ts, 1e-30)
            if rel_K > 1e-4:
                raise ValueError(f"shard {i}: Parseval mismatch rel_K={rel_K:.3e}")
            if rel_K > max_parseval_rel:
                max_parseval_rel = rel_K
            fTq = sum(s["PT_q"]) / sum_q
            fTv = sum(s["PT_v"]) / sum_v
            rel_fq = abs(fTq - s["fT_q"]) / max(s["fT_q"], 1e-30)
            rel_fv = abs(fTv - s["fT_v"]) / max(s["fT_v"], 1e-30)
            if rel_fq > 1e-5 or rel_fv > 1e-5:
                raise ValueError(
                    f"shard {i}: fT mismatch rel_fq={rel_fq:.3e} rel_fv={rel_fv:.3e}"
                )
            max_fT_rel = max(max_fT_rel, rel_fq, rel_fv)

        # GW cutoff, non-negativity, Cauchy-Schwarz
        gw = d["gw"]
        for key in ("LL", "TT", "MIX_LT", "FULL"):
            arr = gw[key]
            if any(x < 0.0 for x in arr):
                raise ValueError(f"shard {i}: negative gw.{key}")
            if any(x != 0.0 for x in arr[97:]):
                raise ValueError(f"shard {i}: nonzero gw.{key} above k=pi cutoff")
            if arr[0] != 0.0:
                raise ValueError(f"shard {i}: nonzero gw.{key}[0]")
        for b in range(1, 97):
            rhs = (
                math.sqrt(gw["LL"][b])
                + math.sqrt(gw["TT"][b])
                + math.sqrt(gw["MIX_LT"][b])
            )
            lhs = math.sqrt(gw["FULL"][b])
            if lhs > rhs * (1.0 + 1e-10) + 1e-30:
                raise ValueError(
                    f"shard {i} bin {b}: Cauchy-Schwarz violated {lhs:.3e} > {rhs:.3e}"
                )

        # gw_history final entry matches gw.FULL and t_now (allowing %.6g rounding of t_now)
        gh = d["gw_history"]
        if not gh:
            raise ValueError(f"shard {i}: empty gw_history")
        t_err = abs(gh[-1]["t"] - d["t_now"])
        if t_err > 5e-3:
            raise ValueError(f"shard {i}: gw_history last t mismatch {t_err:.4f}")
        if t_err > max_gh_t_err:
            max_gh_t_err = t_err
        for b in range(len(gw["FULL"])):
            if abs(gh[-1]["FULL"][b] - gw["FULL"][b]) > 1e-12 * max(gw["FULL"][b], 1.0):
                raise ValueError(f"shard {i} bin {b}: gw_history last FULL != gw.FULL")

        # Cross-check summary.json values
        ss = summary["shards"][i]
        R = d["Rstar"]
        intK2 = sum(
            0.5 * (ts[j][2] ** 2 + ts[j + 1][2] ** 2) * (ts[j + 1][0] - ts[j][0])
            for j in range(len(ts) - 1)
        )
        S_GW = sum(gw["FULL"])
        Q_GW = 0.75 * S_GW / (R * intK2)
        q_err = abs(Q_GW - ss["Q_GW_int"]) / Q_GW
        if q_err > 1e-9:
            raise ValueError(f"shard {i}: summary Q_GW_int mismatch {q_err:.3e}")
        if q_err > max_Q_rel_err:
            max_Q_rel_err = q_err
        P1 = (4.0 * math.pi * b_eff[1] ** 3 / cnt[1]) * gw["FULL"][1]
        P2 = (4.0 * math.pi * b_eff[2] ** 3 / cnt[2]) * gw["FULL"][2]
        sl12 = math.log(P2 / P1) / math.log(b_eff[2] / b_eff[1])
        if abs(sl12 - ss["slope_b1_b2_cont"]) > 1e-9:
            raise ValueError(f"shard {i}: summary slope_b1_b2_cont mismatch")
        if abs(sum(gw["LL"]) / S_GW - ss["LL_over_FULL"]) > 1e-9:
            raise ValueError(f"shard {i}: summary LL_over_FULL mismatch")
        if abs(sum(gw["TT"]) / S_GW - ss["TT_over_FULL"]) > 1e-9:
            raise ValueError(f"shard {i}: summary TT_over_FULL mismatch")
        if abs(sum(gw["MIX_LT"]) / S_GW - ss["MIX_over_FULL"]) > 1e-9:
            raise ValueError(f"shard {i}: summary MIX_over_FULL mismatch")

    # Cross-check exact bin-1 shell occupancy recorded in summary.json
    b1info = summary["normalization"]["bin_1_lattice_bias"]
    if b1info["n_kpi_1"] != cnt[1] or abs(b1info["b_mean_1"] - b_eff[1]) > 1e-12:
        raise ValueError("summary bin_1_lattice_bias mismatch")

    return {
        "max_rel_dE": max_dE,
        "max_abs_Px": max_Px,
        "max_parseval_rel": max_parseval_rel,
        "max_fT_rel": max_fT_rel,
        "max_gh_t_err": max_gh_t_err,
        "max_Q_rel_err": max_Q_rel_err,
    }


def run_tamper_tests(shards, summary, cnt, b_eff):
    cases = []

    def t1(s, sm):
        s[0]["timeseries"][-1][3] *= 1.0 + 1e-6

    def t2(s, sm):
        s[1]["timeseries"][-1][4] += 1e-12

    def t3(s, sm):
        s[2]["timeseries"][-1][1] = 0.05

    def t4(s, sm):
        s[3]["snapshots"][-1]["PL_q"][1] *= 1.05

    def t5(s, sm):
        b = 2
        g = s[4]["gw"]
        bound = (math.sqrt(g["LL"][b]) + math.sqrt(g["TT"][b]) + math.sqrt(g["MIX_LT"][b])) ** 2
        g["FULL"][b] = bound * 1.05

    def t6(s, sm):
        s[5]["gw_history"][-1]["FULL"][1] *= 1.01

    def t7(s, sm):
        sm["shards"][0]["Q_GW_int"] *= 1.01

    tests = [
        ("T1_energy_drift", t1),
        ("T2_momentum_drift", t2),
        ("T3_fv_non_monotone", t3),
        ("T4_parseval_exceed_K", t4),
        ("T5_gw_cauchy_schwarz", t5),
        ("T6_gw_history_mismatch", t6),
        ("T7_summary_efficiency_mismatch", t7),
    ]
    for name, fn in tests:
        s_bad = copy.deepcopy(shards)
        sm_bad = copy.deepcopy(summary)
        fn(s_bad, sm_bad)
        rejected = False
        reason = ""
        try:
            verify_dataset(s_bad, sm_bad, cnt, b_eff)
        except ValueError as e:
            rejected = True
            reason = str(e)
        if not rejected:
            raise RuntimeError(f"tamper test {name} was NOT rejected!")
        cases.append((name, reason))
    return cases


def main():
    n_files = verify_data_manifest()
    shards = [
        json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes()).decode("utf-8"))
        for i in range(8)
    ]
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    aux = json.loads(
        gzip.decompress((DATA / "auxiliary_checks.json.gz").read_bytes()).decode("utf-8")
    )
    if not is_finite_tree(summary) or not is_finite_tree(aux):
        raise ValueError("non-finite value in summary.json or auxiliary_checks.json.gz")
    cnt, b_eff = compute_lattice_shells(192, 96)
    stats = verify_dataset(shards, summary, cnt, b_eff)
    tampers = run_tamper_tests(shards, summary, cnt, b_eff)

    print("PC-5811 VERIFICATION PASSED")
    print(f"data_manifest_files={n_files} shards={len(shards)} lattice_N=192")
    print(f"bin1_n_kpi={cnt[1]} bin1_n_over_4pi={cnt[1]/(4.0*math.pi):.4f} bin1_b_mean={b_eff[1]:.4f}")
    print(f"max_rel_dE={stats['max_rel_dE']:.3e} max_abs_Px={stats['max_abs_Px']:.3e}")
    print(f"max_parseval_rel={stats['max_parseval_rel']:.3e} max_fT_rel={stats['max_fT_rel']:.3e}")
    print(f"max_gh_t_err={stats['max_gh_t_err']:.4f} max_Q_rel_err={stats['max_Q_rel_err']:.3e}")
    for gname, g in summary["paired_groups"].items():
        print(
            f"group={gname} L/R*={g['L_over_Rstar']['mean']:.3f} R*/dw={g['Rstar_over_dwall']['mean']:.2f} "
            f"k1_eff*R*={g['k1_Rstar_eff']['mean']:.3f} Q_GW_int={g['Q_GW_int']['mean']:.5f}+/-{g['Q_GW_int']['half_range']:.5f} "
            f"pk_kR_eff={g['pk_cont_kRstar_eff']['mean']:.3f} sl12_cont={g['slope_b1_b2_cont']['mean']:+.3f}"
        )
    print(
        f"aux_nyquist_max_rel_dS={summary['audit_bounds_from_auxiliary_checks']['nyquist_max_rel_dS']:.3e} "
        f"aux_nyquist_max_rel_b1_31={summary['audit_bounds_from_auxiliary_checks']['nyquist_max_rel_b1_31']:.3e} "
        f"aux_dt_halving_max_rel_dS={summary['audit_bounds_from_auxiliary_checks']['dt_halving_max_rel_dS']:.3e}"
    )
    print(f"tamper_tests_rejected={len(tampers)}/{len(tampers)}")
    for name, _ in tampers:
        print(f"  REJECTED {name}")


if __name__ == "__main__":
    main()
