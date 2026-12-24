#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-015532 (magnetic braiding partial result)."""

import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys
from fractions import Fraction
from typing import Dict, List, Tuple


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_gz_bytes(path: str) -> bytes:
    with gzip.open(path, "rb") as f:
        return f.read()


def load_gz_json(path: str) -> dict:
    return json.loads(load_gz_bytes(path).decode("utf-8"))


def check_manifest(data_dir: str, manifest: dict) -> List[str]:
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("unexpected manifest schema")
    if manifest.get("problem_id") != "PC-015532":
        raise ValueError("unexpected manifest problem_id")
    artifacts = manifest.get("artifacts", {})
    expected = ["problem.json.gz", "solve.cpp.gz"] + [f"results_{i}.json.gz" for i in range(8)]
    if sorted(artifacts.keys()) != sorted(expected):
        raise ValueError("manifest artifact set mismatch")
    for name in expected:
        entry = artifacts[name]
        path = os.path.join(data_dir, name)
        if not os.path.isfile(path):
            raise ValueError(f"missing artifact: {name}")
        raw = open(path, "rb").read()
        if len(raw) != entry["bytes"]:
            raise ValueError(f"byte length mismatch for {name}")
        if sha256_bytes(raw) != entry["sha256"]:
            raise ValueError(f"sha256 mismatch for {name}")
    return expected


def verify_problem_meta(meta: dict) -> None:
    if meta.get("id") != "PC-015532" or meta.get("no") != 15532:
        raise ValueError("problem metadata ID mismatch")
    if meta.get("status") != "partially_resolved":
        raise ValueError("unexpected problem status")


def verify_if_ssprk3_theorem(
    s2_c0: Fraction = Fraction(3, 4),
    s2_c1: Fraction = Fraction(1, 4),
    s3_c0: Fraction = Fraction(1, 3),
    s3_c2: Fraction = Fraction(2, 3),
    expected_mult: Fraction = Fraction(7, 6),
) -> dict:
    """Exact symbolic check of G(x) = sum_k w_k exp(-a_k x) for solve.cpp IF-SSP-RK3."""
    if s2_c0 + s2_c1 != 1 or s3_c0 + s3_c2 != 1:
        raise ValueError("SSP-RK3 convex weights must sum to 1")

    # Stage 1: u1 = 1 * exp(-1*x)
    # Stage 2: u2 = exp(-1/2*x) * (s2_c0 + s2_c1 * u1)
    # Stage 3: u3 = s3_c0 * exp(-1*x) + s3_c2 * exp(-1/2*x) * u2
    terms = {}  # type: Dict[Fraction, Fraction]

    def add_term(exp_rate: Fraction, coeff: Fraction) -> None:
        terms[exp_rate] = terms.get(exp_rate, Fraction(0)) + coeff

    add_term(Fraction(1, 1), s3_c0)
    add_term(Fraction(1, 1), s3_c2 * s2_c0)
    add_term(Fraction(2, 1), s3_c2 * s2_c1)

    g0 = sum(terms.values(), Fraction(0))
    if g0 != 1:
        raise ValueError(f"G(0)={g0} != 1")

    # Taylor coefficients c_n in G(x) = sum_n c_n x^n
    c1 = -sum(w * a for a, w in terms.items())
    c2 = sum(w * a * a for a, w in terms.items()) / Fraction(2, 1)
    c3 = -sum(w * a * a * a for a, w in terms.items()) / Fraction(6, 1)

    eff_mult = -c1
    if eff_mult != expected_mult:
        raise ValueError(f"effective diffusivity multiplier {eff_mult} != {expected_mult}")

    # Advective operator (exp -> 1): u1 = u0+L, u2 = u0+(s2_c1)L, u3 = u0+L
    adv_mult = s3_c2 * (s2_c1 * Fraction(2, 1) + Fraction(1, 1))
    if adv_mult != Fraction(1, 1):
        raise ValueError(f"advective multiplier {adv_mult} != 1")

    eta_nom = Fraction(1, 1000)
    L_box = Fraction(5, 1)
    B0 = Fraction(1, 1)
    eta_eff = eff_mult * eta_nom
    rm_eff = L_box * B0 / eta_eff
    s_perp_eff = Fraction(1, 1) / eta_eff

    return {
        "terms": {str(k): str(v) for k, v in sorted(terms.items())},
        "c1": str(c1),
        "c2": str(c2),
        "c3": str(c3),
        "eff_mult": str(eff_mult),
        "excess": str(eff_mult - 1),
        "eta_eff": str(eta_eff),
        "rm_axial_eff": str(rm_eff),
        "s_perp_eff": str(s_perp_eff),
    }


def verify_solve_source(src_text: str) -> None:
    required_snippets = [
        "0.75 * Omega0",
        "0.25 * a1r",
        "(1.0/3.0) * e_o1 * Omega0",
        "(2.0/3.0) * e_oh * (Omega",
        "S_bot += mult * (-cfg.B0 * k2[i] * pb);",
        "S_top += mult * (-cfg.B0 * k2[i] * pt);",
        "S_bot - S_top",
        "qn_z += mult * cfg.nu * o2;",
        "qe_z += mult * cfg.eta * (k2i * k2i) * a2;",
    ]
    for sn in required_snippets:
        if sn not in src_text:
            raise ValueError(f"missing expected solver snippet: {sn}")


def verify_dataset_record(d: dict, eff_mult: float = 7.0 / 6.0) -> dict:
    if d.get("pc") != "PC-15532":
        raise ValueError("unexpected pc field")
    if d.get("status") != "ok":
        raise ValueError("run status is not ok")
    p = d["params"]
    s = d["stats"]
    ts = d["time_series"]
    qs = d["q_per_slab"]
    sp = d["spectrum"]

    if (p["nx"], p["ny"], p["nz"]) != (96, 96, 64):
        raise ValueError("unexpected grid dimensions")
    if p["L"] != 5.0 or p["B0"] != 1.0 or p["eta"] != 0.001 or p["nu"] != 0.001:
        raise ValueError("unexpected physical parameters")
    if p["t_end"] < 160.0 - 1e-9:
        raise ValueError(f"truncated run: t_end={p['t_end']}")

    if len(ts) < 2:
        raise ValueError("time_series too short")
    for row in ts:
        for key in ("t", "Ek", "Em", "Q_nu", "Q_eta", "S_in", "J_max", "J_kurt"):
            val = row[key]
            if not math.isfinite(val):
                raise ValueError(f"non-finite {key} in time_series")
        for key in ("Ek", "Em", "Q_nu", "Q_eta", "J_max", "J_kurt"):
            if row[key] < 0.0:
                raise ValueError(f"negative {key} in time_series")

    t_stat = p["t_stat"]
    win = [r for r in ts if r["t"] >= t_stat - 1e-12]
    if len(win) != d["nheat"] or len(win) == 0:
        raise ValueError("nheat mismatch with stationary window count")

    def close(a: float, b: float, tol: float = 1e-8) -> bool:
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))

    q_vals = [r["Q_eta"] + r["Q_nu"] for r in win]
    qe_vals = [r["Q_eta"] for r in win]
    qn_vals = [r["Q_nu"] for r in win]
    sin_vals = [r["S_in"] for r in win]
    ek_vals = [r["Ek"] for r in win]
    em_vals = [r["Em"] for r in win]
    jm_vals = [r["J_max"] for r in win]
    jk_vals = [r["J_kurt"] for r in win]

    Q_ts = statistics.mean(q_vals)
    Qe_ts = statistics.mean(qe_vals)
    Qn_ts = statistics.mean(qn_vals)
    S_ts = statistics.mean(sin_vals)
    Ek_ts = statistics.mean(ek_vals)
    Em_ts = statistics.mean(em_vals)
    Jm_ts = statistics.mean(jm_vals)
    Jm_peak = max(jm_vals)
    Jk_ts = statistics.mean(jk_vals)
    dt_win = win[-1]["t"] - win[0]["t"]
    dEdt_ts = ((win[-1]["Ek"] + win[-1]["Em"]) - (win[0]["Ek"] + win[0]["Em"])) / dt_win

    checks = [
        ("Q_mean", Q_ts, s["Q_mean"]),
        ("Q_eta_mean", Qe_ts, s["Q_eta_mean"]),
        ("Q_nu_mean", Qn_ts, s["Q_nu_mean"]),
        ("ohmic_fraction", Qe_ts / Q_ts, s["ohmic_fraction"]),
        ("S_in_mean", S_ts, s["S_in_mean"]),
        ("E_k_mean", Ek_ts, s["E_k_mean"]),
        ("E_m_mean", Em_ts, s["E_m_mean"]),
        ("J_max_mean", Jm_ts, s["J_max_mean"]),
        ("J_max_peak", Jm_peak, s["J_max_peak"]),
        ("J_kurtosis_mean", Jk_ts, s["J_kurtosis_mean"]),
        ("dEdt_window", dEdt_ts, s["dEdt_window"]),
    ]
    for name, a, b in checks:
        if not close(a, b, tol=1e-7):
            raise ValueError(f"stat mismatch for {name}: {a} vs {b}")

    if len(qs) != 64 or any(q < 0.0 or not math.isfinite(q) for q in qs):
        raise ValueError("invalid q_per_slab array")
    if not close(sum(qs), s["Q_mean"], tol=1e-7):
        raise ValueError(f"q_per_slab sum mismatch: {sum(qs)} vs {s['Q_mean']}")

    bins = sp["k_perp_bins"]
    ek_sp = sp["E_k_spec"]
    em_sp = sp["E_m_spec"]
    if len(bins) != 33 or len(ek_sp) != 33 or len(em_sp) != 33:
        raise ValueError("unexpected spectrum length")
    if any(x < 0.0 or not math.isfinite(x) for x in ek_sp + em_sp):
        raise ValueError("invalid spectrum values")
    em_sum = sum(em_sp)
    tail_em = sum(em_sp[20:]) / em_sum
    if tail_em >= 1e-8:
        raise ValueError(f"unresolved magnetic spectral tail: {tail_em}")

    Q_rep = s["Q_mean"]
    Q_eff = eff_mult * Q_rep
    S = s["S_in_mean"]
    dE = s["dEdt_window"]
    eb_raw = abs(S - Q_rep - dE) / Q_rep
    eb_eff = abs(S - Q_eff - dE) / Q_eff
    if not (0.160 <= eb_raw <= 0.180):
        raise ValueError(f"unexpected raw energy balance residual: {eb_raw}")
    if eb_eff >= 0.006:
        raise ValueError(f"7/6-corrected energy balance residual too large: {eb_eff}")

    tau_A = p["L"] / p["B0"]
    b_rms = math.sqrt(2.0 * s["E_m_mean"] / p["L"])
    v_rms = math.sqrt(2.0 * s["E_k_mean"] / p["L"])
    return {
        "task_id": d["task_id"],
        "v_p": p["v_p"],
        "tau_c": p["tau_c"],
        "tau_c_over_tau_A": p["tau_c"] / tau_A,
        "kubo_box": p["v_p"] * p["tau_c"],
        "t_end": p["t_end"],
        "n_ts": len(ts),
        "n_win": len(win),
        "S_in": S,
        "Q_rep": Q_rep,
        "Q_eff": Q_eff,
        "dEdt": dE,
        "eb_raw": eb_raw,
        "eb_eff": eb_eff,
        "eb_factor": eb_raw / eb_eff,
        "f_ohm": s["ohmic_fraction"],
        "b_rms": b_rms,
        "v_rms": v_rms,
        "chi": b_rms * p["L"] / p["B0"],
        "Em_over_Ek": s["E_m_mean"] / s["E_k_mean"],
        "J_max_peak": s["J_max_peak"],
        "J_rms": s["J_rms_mean"],
        "Jm_over_Jr": s["J_max_peak"] / s["J_rms_mean"],
        "K_J": s["J_kurtosis_mean"],
        "Qeff_over_vp2": Q_eff / (p["v_p"] ** 2),
        "Sin_over_vp2": S / (p["v_p"] ** 2),
        "tail_em": tail_em,
    }


def ols_slope(xs: List[float], ys: List[float]) -> float:
    mx = statistics.mean(xs)
    my = statistics.mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def run_tamper_tests(data_dir: str, manifest: dict, meta: dict, d0: dict) -> Tuple[int, int]:
    tests = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except Exception:
            tests.append((name, True))
        else:
            tests.append((name, False))

    # 1. Manifest sha256 mismatch
    m1 = copy.deepcopy(manifest)
    m1["artifacts"]["results_0.json.gz"]["sha256"] = "0" * 64
    expect_fail("manifest_sha256_mismatch", lambda: check_manifest(data_dir, m1))

    # 2. Manifest missing artifact
    m2 = copy.deepcopy(manifest)
    del m2["artifacts"]["results_7.json.gz"]
    expect_fail("manifest_missing_artifact", lambda: check_manifest(data_dir, m2))

    # 3. Problem ID mismatch
    pm = copy.deepcopy(meta)
    pm["id"] = "PC-099999"
    expect_fail("problem_id_mismatch", lambda: verify_problem_meta(pm))

    # 4. Amplified RK3 multiplier tampered
    expect_fail("rk3_multiplier_tampered", lambda: verify_if_ssprk3_theorem(expected_mult=Fraction(1, 1)))

    # 5. Stage-2 coefficient tampered
    expect_fail("stage2_coeff_tampered", lambda: verify_if_ssprk3_theorem(s2_c0=Fraction(1, 2), s2_c1=Fraction(1, 2)))

    # 6. Time-series Q_eta perturbed
    d6 = copy.deepcopy(d0)
    d6["time_series"][-1]["Q_eta"] += 1e-3
    expect_fail("ts_Q_eta_perturbed", lambda: verify_dataset_record(d6))

    # 7. S_in sign flipped
    d7 = copy.deepcopy(d0)
    d7["stats"]["S_in_mean"] = -d7["stats"]["S_in_mean"]
    for row in d7["time_series"]:
        row["S_in"] = -row["S_in"]
    expect_fail("S_in_sign_flipped", lambda: verify_dataset_record(d7))

    # 8. q_per_slab sum mismatch
    d8 = copy.deepcopy(d0)
    d8["q_per_slab"][0] *= 2.0
    expect_fail("q_per_slab_sum_mismatch", lambda: verify_dataset_record(d8))

    # 9. Negative Ek injected
    d9 = copy.deepcopy(d0)
    d9["time_series"][0]["Ek"] = -1e-6
    expect_fail("negative_Ek_injected", lambda: verify_dataset_record(d9))

    # 10. Truncated t_end
    d10 = copy.deepcopy(d0)
    d10["params"]["t_end"] = 100.0
    expect_fail("truncated_t_end", lambda: verify_dataset_record(d10))

    # 11. Unresolved spectral tail injected
    d11 = copy.deepcopy(d0)
    d11["spectrum"]["E_m_spec"][-1] = sum(d11["spectrum"]["E_m_spec"]) * 0.01
    expect_fail("unresolved_spectral_tail", lambda: verify_dataset_record(d11))

    # 12. 7/6 corrected energy balance fails if wrong multiplier used
    expect_fail("wrong_eff_mult_balance", lambda: verify_dataset_record(d0, eff_mult=1.0))

    rejected = sum(1 for _, ok in tests if ok)
    for name, ok in tests:
        if not ok:
            raise RuntimeError(f"tamper test failed to reject: {name}")
    return rejected, len(tests)


def main() -> int:
    root = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(root, "data")
    manifest = json.loads(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8").read())

    artifacts = check_manifest(data_dir, manifest)
    meta = load_gz_json(os.path.join(data_dir, "problem.json.gz"))
    verify_problem_meta(meta)

    src_text = load_gz_bytes(os.path.join(data_dir, "solve.cpp.gz")).decode("utf-8")
    verify_solve_source(src_text)

    thm = verify_if_ssprk3_theorem()

    datasets = []
    d0 = None
    total_ts = 0
    total_win = 0
    for i in range(8):
        d = load_gz_json(os.path.join(data_dir, f"results_{i}.json.gz"))
        if i == 0:
            d0 = d
        rec = verify_dataset_record(d)
        datasets.append(rec)
        total_ts += rec["n_ts"]
        total_win += rec["n_win"]

    rejected, total_tamper = run_tamper_tests(data_dir, manifest, meta, d0)

    print("PC-015532 VERIFICATION PASSED")
    print(f"manifest_artifacts: {len(artifacts)}/10 SHA-256 verified")
    print(f"problem: {meta['id']} (no={meta['no']}, status={meta['status']})")
    print(
        f"if_ssprk3_theorem: G(x)=(5/6)e^(-x)+(1/6)e^(-2x) "
        f"c1={thm['c1']} c2={thm['c2']} c3={thm['c3']} "
        f"eff_mult={thm['eff_mult']} eta_eff={thm['eta_eff']} "
        f"Rm_eff={thm['rm_axial_eff']} S_perp_eff={thm['s_perp_eff']}"
    )
    print(f"datasets_verified: {len(datasets)}/8 total_ts_rows={total_ts} stationary_rows={total_win}")
    print("task vp    tc  tc/tA K_box S_in         Q_rep        Q_eff(7/6)   dEdt         eb_raw  eb_7/6  eb_fac  f_ohm  Em/Ek  Jm/Jr  K_J   Qeff/vp2 S_in/vp2 tail_Em")
    for r in datasets:
        print(
            f"{r['task_id']:<4d} {r['v_p']:.3f} {r['tau_c']:<3.0f} {r['tau_c_over_tau_A']:<5.1f} {r['kubo_box']:<5.2f} "
            f"{r['S_in']:.5e}  {r['Q_rep']:.5e}  {r['Q_eff']:.5e}  {r['dEdt']:+.4e}  "
            f"{r['eb_raw']:.5f} {r['eb_eff']:.5f} {r['eb_factor']:<7.1f} "
            f"{r['f_ohm']:.4f} {r['Em_over_Ek']:<6.2f} {r['Jm_over_Jr']:<6.2f} {r['K_J']:.3f} "
            f"{r['Qeff_over_vp2']:<8.4f} {r['Sin_over_vp2']:<8.4f} {r['tail_em']:.2e}"
        )

    for tc in (20.0, 60.0):
        sub = [r for r in datasets if r["tau_c"] == tc]
        xs = [math.log(r["v_p"]) for r in sub]
        aQ = ols_slope(xs, [math.log(r["Q_eff"]) for r in sub])
        aS = ols_slope(xs, [math.log(r["S_in"]) for r in sub])
        drop_S = (sub[-1]["Sin_over_vp2"] / sub[0]["Sin_over_vp2"] - 1.0) * 100.0
        drop_Q = (sub[-1]["Qeff_over_vp2"] / sub[0]["Qeff_over_vp2"] - 1.0) * 100.0
        print(
            f"scaling_tau_c_{int(tc)}: alpha_Qeff={aQ:.4f} alpha_Sin={aS:.4f} "
            f"Sin_vp2_change={drop_S:+.1f}% Qeff_vp2_change={drop_Q:+.1f}%"
        )

    print(f"max_eb_raw: {max(r['eb_raw'] for r in datasets):.5f}")
    print(f"min_eb_raw: {min(r['eb_raw'] for r in datasets):.5f}")
    print(f"max_eb_eff: {max(r['eb_eff'] for r in datasets):.5f}")
    print(f"min_eb_eff: {min(r['eb_eff'] for r in datasets):.5f}")
    print(f"max_tail_em: {max(r['tail_em'] for r in datasets):.2e}")
    print(f"tamper_tests_rejected: {rejected}/{total_tamper}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
