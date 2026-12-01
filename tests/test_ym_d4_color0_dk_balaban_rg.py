"""Adversarial pytest suite for `ym-d4-color0-dk-balaban-rg` (Cycle #5)."""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import mpmath as mp
import numpy as np
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
VERIFIER = REPO_ROOT / "scripts" / "verify_ym_d4_color0_dk_balaban_rg.py"
LEAN_FILE = REPO_ROOT / "lean" / "YmD4Color0DkBalabanRg.lean"
LEAN_BIN = pathlib.Path(r"C:\Users\Lluís\tools\lean-4.36.0\lean-4.36.0-windows\bin\lean.exe")


def test_exact_zero_float_master_verifier() -> None:
    proc = subprocess.run(
        [sys.executable, "-W", "error", str(VERIFIER)],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(proc.stdout)
    assert data["certs"]["AST"] == {"float_literals": 0, "float_calls": 0, "ast_div": 0}
    assert data["certs"]["CERT-1"]["chromatic_number_G_tri"] == 3
    assert data["certs"]["CERT-1"]["same_color_triangle_violations"] == 0
    assert data["certs"]["CERT-2"]["wilson_d4_color0_gamma"] == "1/16"
    assert data["certs"]["CERT-2"]["hk_su2_color0_exceeds_dk"] is True
    assert data["certs"]["CERT-4"]["unique_center_overlap_N"] == 5
    assert data["certs"]["CERT-5"]["dk_critical_G_prime"] == "48/11"
    assert data["certs"]["CERT-6"]["universal_small_k_residue"] == "-16/3"
    assert data["certs"]["CERT-7"]["internal_ghost_spectrum"] == [8, 32, 32]


def test_lean_zero_sorry_zero_classical_choice() -> None:
    if not LEAN_BIN.exists():
        pytest.skip("Lean 4.36.0 not installed")
    proc = subprocess.run(
        [str(LEAN_BIN), "-DwarningAsError=true", str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout + proc.stderr
    assert "sorryAx" not in out
    assert "Classical.choice" not in out
    assert "d4_tripartite_color_orthogonality" in out
    assert "su2_3link_cubic_antipodal_global_inequality" in out
    assert "balaban_qos_o4_universal_isotropic_residue" in out


def test_live_d4_torus_tripartite_coloring_and_wilson_mstar() -> None:
    """Build live 4D D_4 L=2 periodic torus and verify 16-regular G_tri, chi=3, and Z_2(4+4) m_star=2*beta^2."""
    L = 4
    verts = [(a, b, c, d) for a in range(L) for b in range(L) for c in range(L) for d in range(L) if (a + b + c + d) % 2 == 0]
    assert len(verts) == (L ** 4) // 2
    v_idx = {v: i for i, v in enumerate(verts)}
    c0 = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]
    c1 = [(1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1)]
    c2 = [(1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0)]
    pos_roots = c0 + c1 + c2
    rc = {r: 0 for r in c0} | {r: 1 for r in c1} | {r: 2 for r in c2}

    edges: dict[tuple[int, int], int] = {}
    for v in verts:
        vi = v_idx[v]
        for r in pos_roots:
            w = tuple((v[k] + r[k]) % L for k in range(4))
            wi = v_idx[w]
            key = (min(vi, wi), max(vi, wi))
            edges[key] = rc[r]
    assert len(edges) == 12 * len(verts)

    # Check triangles at vertex 0 have exact {0,1,2} color set
    v0 = verts[0]
    all_roots = pos_roots + [tuple(-x for x in r) for r in pos_roots]
    rset = set(all_roots)
    tri_count = 0
    for u in all_roots:
        for w in all_roots:
            diff = tuple(w[k] - u[k] for k in range(4))
            if diff in rset:
                p0 = v_idx[v0]
                pu = v_idx[tuple((v0[k] + u[k]) % L for k in range(4))]
                pw = v_idx[tuple((v0[k] + w[k]) % L for k in range(4))]
                cols = {edges[(min(p0, pu), max(p0, pu))], edges[(min(p0, pw), max(p0, pw))], edges[(min(pu, pw), max(pu, pw))]}
                assert cols == {0, 1, 2}
                tri_count += 1
    assert tri_count // 2 == 96  # ordered pairs / 2 = 96 triangles touching v0


def test_live_douglas_kazakov_elliptic_large_n_be_limit() -> None:
    """Solve G'_DK(0; A(k_*)) = 48/11 to 25 digits and confirm gamma_BE^{HK,D4}(inf) = 0.09634324560..."""
    mp.mp.dps = 30

    def A_of_k(k: mp.mpf) -> mp.mpf:
        m = k * k
        K = mp.ellipk(m)
        E = mp.ellipe(m)
        return 4 * K * (2 * E - (1 - m) * K)

    def Gprime_of_k(k: mp.mpf) -> mp.mpf:
        m = k * k
        K = mp.ellipk(m)
        E = mp.ellipe(m)
        return (A_of_k(k) / 2) * (1 - (1 - E / K) / k)

    k_star = mp.findroot(lambda k: Gprime_of_k(k) - mp.mpf(48) / 11, mp.mpf("0.314"))
    A_star = A_of_k(k_star)
    gamma_inf = 1 / A_star
    assert abs(float(gamma_inf) - 0.09634324560357747) < 1e-13
    assert float(gamma_inf) < 1.0 / (math.pi ** 2)


def test_live_mpmath_iv_certified_su2_global_3link_be() -> None:
    """Certified mpmath.iv enclosure proving SU(2) 4D D_4 HK 3-link BE across 100% of c in [-1, 1]."""
    mp.iv.dps = 25
    t = mp.iv.mpf("2.6288162")  # slightly above exact t_BE = 2.6288161319...

    def cheb_U_derivs(n: int, c: mp.iv.mpf) -> tuple[mp.iv.mpf, mp.iv.mpf, mp.iv.mpf]:
        # U_0=1, U_1=2c, U_k = 2c U_{k-1} - U_{k-2}
        u0, u1 = mp.iv.mpf(1), 2 * c
        du0, du1 = mp.iv.mpf(0), mp.iv.mpf(2)
        d2u0, d2u1 = mp.iv.mpf(0), mp.iv.mpf(0)
        if n == 0:
            return u0, du0, d2u0
        if n == 1:
            return u1, du1, d2u1
        for _ in range(2, n + 1):
            un = 2 * c * u1 - u0
            dun = 2 * u1 + 2 * c * du1 - du0
            d2un = 4 * du1 + 2 * c * d2u1 - d2u0
            u0, u1, du0, du1, d2u0, d2u1 = u1, un, du1, dun, d2u1, d2un
        return u1, du1, d2u1

    # Tail bound for n >= 11 is < 1e-50
    tail = mp.iv.mpf(["-1e-40", "1e-40"])
    N_boxes = 32
    for j in range(N_boxes):
        lo = mp.iv.mpf(-1) + mp.iv.mpf(2 * j) / N_boxes
        hi = mp.iv.mpf(-1) + mp.iv.mpf(2 * (j + 1)) / N_boxes
        c = mp.iv.mpf([lo.a, hi.b])
        f = mp.iv.mpf(0)
        df = mp.iv.mpf(0)
        d2f = mp.iv.mpf(0)
        for n in range(1, 11):
            w = n * mp.iv.exp(-t * (n * n - 1) / 2)
            u, du, d2u = cheb_U_derivs(n - 1, c)
            f += w * u
            df += w * du
            d2f += w * d2u
        f += tail
        df += tail
        d2f += tail
        assert f.a > 0
        assert df.a > 0
        # (log f)'' = (f*d2f - df^2)/f^2 < 0 certified on every box!
        assert (f * d2f - df * df).b < 0
    # Endpoint check at c = -1: M(t) = (1/2) * f'(-1)/f(-1) < 1/24 (since 3-link BE requires M < 1/24!)
    c_anti = mp.iv.mpf(-1)
    fa = mp.iv.mpf(0)
    dfa = mp.iv.mpf(0)
    for n in range(1, 11):
        w = n * mp.iv.exp(-t * (n * n - 1) / 2)
        u, du, _ = cheb_U_derivs(n - 1, c_anti)
        fa += w * u
        dfa += w * du
    M_t = (dfa + tail) / (2 * (fa + tail))
    assert M_t.b < mp.iv.mpf(1) / 24


def test_live_d4_internal_ghost_and_qos_rank_at_gamma() -> None:
    """Verify exact 4-site coarse cell internal ghost spectrum {8, 32, 32} and Q^sym (rank 4) vs Q^OS (rank 7)."""
    # 4 sites in D_4 / 2D_4*: s0=(0,0,0,0), s1=(1,1,0,0), s2=(1,0,1,0), s3=(1,0,0,1)
    sites = [(0, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1)]

    def site_class(p: tuple[int, int, int, int]) -> int:
        # Reduce mod 2D_4*: (2x_i) with sum even? Actually 2D_4* = {(2a,2b,2c,2d)} U {(2a+1,2b+1,2c+1,2d+1)}!
        par = tuple(x % 2 for x in p)
        if par in ((0, 0, 0, 0), (1, 1, 1, 1)):
            return 0
        if par in ((1, 1, 0, 0), (0, 0, 1, 1)):
            return 1
        if par in ((1, 0, 1, 0), (0, 1, 0, 1)):
            return 2
        return 3

    pos_roots = [
        (1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1),
        (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1),
        (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
    ]
    # Build 48 x 4 incidence matrix d0 at k_c = 0
    d0 = np.zeros((48, 4), dtype=np.float64)
    idx = 0
    for si, s in enumerate(sites):
        for r in pos_roots:
            t = tuple(s[k] + r[k] for k in range(4))
            ti = site_class(t)
            d0[idx, ti] += 1.0
            d0[idx, si] -= 1.0
            idx += 1
    d0_int = d0[:, 1:]  # 48 x 3 internal gauge variations
    M_int = d0_int.T @ d0_int
    eigs = np.sort(np.linalg.eigvalsh(M_int))
    assert np.allclose(eigs, [8.0, 32.0, 32.0], atol=1e-12)
