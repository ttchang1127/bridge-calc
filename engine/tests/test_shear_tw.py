"""腹板抗剪（109.01 §8.20）測試。

期望值來源：①手算（kgf、cm 制逐步算，算式寫在各測試裡）；②shear_independent.py（另寫的獨立算法）。
沒有任何期望值是抄引擎輸出。
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
import shear_independent as ind
from bridgecalc import (Section, TendonGroup, allowables, continuous_prestress, factored_TW, groups_prestress_at,
                        haunch_profile, cont_shear_design_scan, parabola_seg, phiVn, principal_tension, secondary_moment_at,
                        secondary_shear, shear_section_TW, shear_web, taiwan_cont_shear_at, Mcr_TW, Vci_TW, Vcw_TW,
                        effective_depth_TW, sqrt_fc_TW, PHI_V_TW)
from bridgecalc import influence_cont
from bridgecalc.staging import staged_shear_states

SEC = Section(5.065e6, 3.287e12, 1329, 2100)
W = SEC.A / 1e6 * 24.5
KGF = 9.80665


def near(a, b, rel=1e-6):
    assert abs(a - b) <= rel * max(abs(b), 1e-12), "%r != %r" % (a, b)


def test_unit_conversion_from_kgf():
    """0.93√f'c：f'c 40 MPa＝407.8865 kgf/cm²，√＝20.19620 → 18.78247 kgf/cm²＝1.841931 MPa（＝0.29124√40）。"""
    near(sqrt_fc_TW(0.93, 40), 1.8419306811, 1e-9)
    near(sqrt_fc_TW(0.93, 40) / math.sqrt(40), 0.291235, 1e-5)     # 規範 p.166 MPa 式印 0.1291，是誤植
    assert abs(sqrt_fc_TW(0.93, 40) / math.sqrt(40) - 0.1291) > 0.15


def test_Vcw_hand():
    """b'＝25、d＝168 cm、f_pc＝47.7148 kgf/cm²、V_p＝100,000 kgf：(18.78247＋14.31444)×4,200＋100,000＝239,006.3 kgf。"""
    fpc = 23700e3 / 5.065e6
    near(Vcw_TW(40, fpc, 250, 1680, 100000 * KGF), 239006.327780 * KGF, 1e-8)
    near(Vcw_TW(40, fpc, 250, 1680, 0) - Vcw_TW(40, fpc, 250, 1680, -5e5), 5e5, 1e-9)       # V_p 不利照樣扣


def test_Mcr_hand():
    """I/Y_t＝3.287e8/132.9；(32.31392＋150−90)＝92.31392 → 228,318,927 kgf·cm。"""
    near(Mcr_TW(40, 150 * 0.0980665, 90 * 0.0980665, 3.287e12, 1329), 228318926.889 * KGF * 10, 1e-9)


def test_Vci_hand_floor_and_zero_moment():
    """0.16√f'c·b'd＝13,571.85；V_d 50,000；V_i·M_cr/M_max＝60,000×0.7610631＝45,663.8 → 109,235.6 kgf；下限 38,170.8。"""
    Mcr = 228318926.889 * KGF * 10
    near(Vci_TW(40, 250, 1680, 50000 * KGF, 60000 * KGF, 3e8 * KGF * 10, Mcr), 109235.631624 * KGF, 1e-8)
    near(Vci_TW(40, 250, 1680, 1000 * KGF, 500 * KGF, 3e8 * KGF * 10, Mcr), 38170.8175672 * KGF, 1e-9)      # 算得 14,952 → 取下限
    assert Vci_TW(40, 250, 1680, 1e5, 1e5, 0.0, Mcr) == math.inf                                            # M_max＝0：不控制
    assert Vci_TW(40, 250, 1680, 1e5, 1e5, 1e-3, Mcr) == math.inf


def test_phi_depth_and_load_factors_hand():
    assert PHI_V_TW == 0.90
    near(phiVn(2.0e6, 1.0, 1680), 0.9 * (2.0e6 + 420 * 1680))
    assert effective_depth_TW(1500, 2100) == 1680 and effective_depth_TW(1900, 2100) == 1900
    near(factored_TW(100.0, 50.0), 1.3 * (100 + 1.67 * 50))
    near(factored_TW(-100.0, 50.0), 1.3 * (-100 + 83.5))              # β_D＝1.0：恆載不分有利、不利


def test_moment_envelope_uses_TW_factors():
    """抗彎包絡也用臺灣組合 I：恆載不利 1.3、活載 2.171（2026-12-30 起，TC0710 A）。"""
    r = influence_cont.taiwan_cont_envelope([40, 40], W, 20, 2, n_per_span=4)[2]
    assert r.M_dc > 0 and r.M_dw > 0
    near(r.Mu_pos, 1.3 * (r.M_dc + r.M_dw) + 2.171 * r.M_ll_pos, 1e-9)


def test_principal_tension_only_AASHTO_reference():
    assert not hasattr(allowables, "principal_tension_TW")            # 臺灣第 8 章無此容許值
    near(allowables.principal_tension_AASHTO(40), 0.289 * math.sqrt(40))
    near(principal_tension(4.0, 3.0), -2 + math.sqrt(13))
    r = taiwan_cont_shear_at([40], 1.05, "R", W, 20, 2)               # Service III、扣 V_p：手算 τ
    s = shear_section_TW(23700, 200, 0.10, SEC, r, 40, 250)
    dv = max(0.9 * (771 + 200), 0.72 * 2100)
    tau = abs((r.V_dc + r.V_dw + 0.8 * r.V_ll_pos) * 1e3 / 2 - 23700e3 * 0.10 / 2) / (250 * dv)
    near(s.tau, tau, 1e-9)
    near(s.sigma1, principal_tension(23700e3 / 5.065e6, tau), 1e-9)


def _systems():
    cb, ct = -(950 + 80) / 20 ** 2, (300 + 646) / 15 ** 2
    two = [TendonGroup(23700, [parabola_seg(0, 40, 20, 950, cb), parabola_seg(40, 80, 60, 950, cb)]),
           TendonGroup(12557, [parabola_seg(25, 40, 40, -646, ct), parabola_seg(40, 55, 40, -646, ct)])]
    three = [TendonGroup(21000, [parabola_seg(0, 30, 15, 800, -4.0), parabola_seg(30, 70, 50, 700, -3.25),
                                 parabola_seg(70, 100, 85, 800, -4.0)])]
    return {"two": ([40, 40], two), "three": ([30, 40, 30], three)}


def _compare(sp, x, P, e, slope, X):
    """引擎 vs 獨立算法，1% 以內；回傳引擎結果。"""
    xs = [0.0]
    for L in sp:
        xs.append(xs[-1] + L)
    i = max(k for k in range(len(sp)) if xs[k] <= x)
    M2, V2 = X[i] + (X[i + 1] - X[i]) * (x - xs[i]) / sp[i], (X[i + 1] - X[i]) / sp[i]
    s = shear_section_TW(P, e, slope, SEC, taiwan_cont_shear_at(sp, x, "R", W, 20, 2), 40, 250, 2, M2, V2)
    b = ind.section(sp, x, W, 20, 2, P, e, P * slope, X, (SEC.A, SEC.I, SEC.yb, SEC.h), 40, 250, 2)
    for a, v in ((s.Vu, b["Vu"]), (s.Vp, b["Vp"]), (s.Vcw, b["Vcw"]), (s.d / 1e3 * 1e3, b["d"] / 1e3)):
        near(a / 1e3, v, 0.01)
    if b["Vci"] == math.inf:
        assert s.Vci == math.inf
    else:
        near(s.Vci / 1e3, b["Vci"], 0.01)
        assert s.Vci_side == b["side"]
    need = max(max(b["Vu"] / 0.9 - min(b["Vcw"], b["Vci"]), 0) * 1e3 / (420 * b["d"]), 0)
    assert abs(s.Av_s_req - need) <= 0.012, (s.Av_s_req, need)
    return s


def test_simple_beam_sections_against_independent():
    """簡支：近支承由 V_cw、跨中區由 V_ci 控制。"""
    L, P = 40.0, 23700.0
    gov = {}
    for x in (1.05, 3.0, 5.0, 10.0, 13.3, 17.0):
        gov[x] = _compare([L], x, P, 4 * 1109 * x * (L - x) / L ** 2, 4 * 1.109 / L * (1 - 2 * x / L), [0, 0]).governs
    assert gov == {1.05: "Vcw", 3.0: "Vcw", 5.0: "Vci", 10.0: "Vci", 13.3: "Vci", 17.0: "Vci"}


def test_continuous_sections_against_independent():
    """兩跨、三跨連續：正彎矩區、墩旁負彎矩區、V_p 反向都比對。"""
    seen = {"Vci": 0, "Vcw": 0}
    neg = adverse = 0
    for name, xs in (("two", (5.0, 12.0, 25.05, 33.0, 38.95, 41.05)), ("three", (12.0, 28.95, 45.0, 68.95))):
        sp, g = _systems()[name]
        fm, pa = continuous_prestress(sp, g), groups_prestress_at(g)
        for x in xs:
            P, e, Ps = pa(x)
            s = _compare(sp, x, P, e, Ps / P, fm.X)
            seen[s.governs] += 1
            neg += s.Vci_side == -1
            adverse += s.Vp < 0
    assert seen["Vci"] >= 2 and seen["Vcw"] >= 2 and neg >= 2 and adverse >= 1, (seen, neg, adverse)


def test_tension_side_is_decided_with_secondary_moment():
    """x＝32 m：外力彎矩全為負，加上 M2＝＋17,000 才變成下緣受拉。控制側要含 M2 判斷，否則會漏掉 V_ci、偏不安全。"""
    r = taiwan_cont_shear_at([40, 40], 32.0, "R", W, 20, 2)
    assert factored_TW(r.M_dc + r.M_dw, r.M_ll_pos) < 0
    s = _compare([40, 40], 32.0, 15000.0, -400.0, 0.0, [0, 21250.0, 0])
    assert s.governs == "Vci" and s.Vci_side == 1 and s.Vci < 0.6 * s.Vcw


def test_coefficient_only_fix_is_unsafe():
    """只把 V_cw 係數改成 0.93、不加 V_ci：跨中區箍筋會少算。這個斷面 V_ci 控制，V_c 必須遠小於 V_cw。"""
    L, P, x = 40.0, 23700.0, 13.3
    b = ind.section([L], x, W, 20, 2, P, 4 * 1109 * x * (L - x) / L ** 2, P * 4 * 1.109 / L * (1 - 2 * x / L), [0, 0],
                    (SEC.A, SEC.I, SEC.yb, SEC.h), 40, 250, 2)
    r = taiwan_cont_shear_at([L], x, "R", W, 20, 2)
    s = shear_web(P * 1e3, SEC, 1109, 40, 250, r, L * 1e3)
    assert b["Vci"] < 0.7 * b["Vcw"]
    near(s.Vc / 1e3, b["Vci"], 0.01)
    assert b["Vcw"] > b["Vu"] / 0.9 and s.Av_s_req > 0.1              # 只看 V_cw 會說「不需箍筋」


def test_adverse_Vp_reduces_capacity():
    r = taiwan_cont_shear_at([40], 5.0, "R", W, 20, 2)
    a, b = shear_section_TW(20000, 0, 0.05, SEC, r, 40, 250), shear_section_TW(20000, 0, -0.05, SEC, r, 40, 250)
    near(a.Vp, 500e3)
    near(b.Vp, -500e3)
    near(a.Vcw - b.Vcw, 1000e3)
    assert b.Av_s_req > a.Av_s_req


def test_M2_enters_fpe_with_factor_one_and_V2_is_not_reduced():
    """跨中正彎矩側：M2 每 1 kN·m 使 M_cr 減 1 kN·m（因數 1.0）；V2 有利時 V_u 不變，不利時加滿。"""
    r = taiwan_cont_shear_at([40], 10.0, "R", W, 20, 2)
    a, b = (shear_section_TW(23700, 800, 0.05, SEC, r, 40, 250, 2, m2, 0) for m2 in (0.0, 1000.0))
    near(a.Mcr - b.Mcr, 1000e6, 1e-6)
    fav, adv = shear_section_TW(23700, 800, 0.05, SEC, r, 40, 250, 2, 0, -300), shear_section_TW(23700, 800, 0.05, SEC, r, 40, 250, 2, 0, 300)
    near(fav.Vu, a.Vu)
    near(adv.Vu, a.Vu + 150e3)


def test_concurrent_shear_belongs_to_max_moment_position():
    """V_i 用產生最大彎矩的同一載重位置，不是剪力包絡最大值。簡支 x＝10：卡車後軸在 x 上。"""
    r = taiwan_cont_shear_at([40], 10.0, "R", W, 20, 2)
    best = ind.live([40.0], 10.0)[1]
    f = 2 * (1 + ind.impact(40.0))
    near(r.M_ll_pos, best[0] * f, 0.002)
    near(r.V_at_Mpos_hi, best[2] * f, 0.005)
    assert r.V_at_Mpos_lo < r.V_at_Mpos_hi and r.V_at_Mpos_hi <= r.V_ll_pos * 1.01


def test_axle_on_section_takes_smaller_Vci():
    """軸重恰在斷面上：左、右側剪力差一個軸重。手算兩側 V_ci，引擎要取小者。簡支 x＝10、P＝23,700、e＝831.75。"""
    r = taiwan_cont_shear_at([40], 10.0, "R", W, 20, 2)
    s = shear_section_TW(23700, 831.75, 0.05545, SEC, r, 40, 250)
    D, VD, k = r.M_dc + r.M_dw, r.V_dc + r.V_dw, 0.0980665
    q = math.sqrt(40 / k) * k
    fpe = 23700e3 / SEC.A + 23700e3 * 831.75 * SEC.yb / SEC.I
    Mcr = SEC.I / SEC.yb * (1.6 * q + fpe) - D * 1e6
    Mmax = (1.3 * (D + 1.67 * r.M_ll_pos) - D) * 1e6
    side = [(0.16 * q * 500 * 1680 + VD * 1e3 + (1.3 * (VD + 1.67 * v) - VD) * 1e3 * Mcr / Mmax) / 2
            for v in (r.V_at_Mpos_lo, r.V_at_Mpos_hi)]
    assert min(side) < 0.9 * max(side)                                # 兩側差很多，取錯會不安全
    near(s.Vci, min(side), 1e-9)


def test_haunched_section_uses_local_centroid():
    """變斷面：偏心以參考軸給，V_ci 的 f_pe 要用局部形心。手算 M_cr 比對。"""
    st = haunch_profile([40, 40], 10000, 220, 5200, 200, 350, 2, 2100, 400, 6)
    x = 38.95
    s = st.section_at(x)
    r = taiwan_cont_shear_at([40, 40], x, "L", W, 20, 2, stiff=st)
    q = shear_section_TW(30000, -400, 0.03, s, r, 40, 250, 2, 0, 0, yb_ref=st.sec_ref.yb)
    assert q.Vci_side == -1
    eloc = -400 - (st.sec_ref.yb - s.yb)
    fpe = 30000e3 / s.A - 30000e3 * eloc * (s.h - s.yb) / s.I
    fd = -(r.M_dc + r.M_dw) * 1e6 * (s.h - s.yb) / s.I
    near(q.Mcr, s.I / (s.h - s.yb) * (1.6 * math.sqrt(40 / 0.0980665) * 0.0980665 + fpe - fd), 1e-9)


def test_staged_states_are_checked_together():
    """逐跨施工：t₁ 用簡支恆載 w(L/2−a)、w·a(L−a)/2；兩狀態取需要箍筋較多者。"""
    sp, g = _systems()["two"]
    r = taiwan_cont_shear_at(sp, 12.0, "R", W, 20, 2)
    st = staged_shear_states(sp, r, W, 0.7)
    near(st[0][0], W * (20 - 12))
    near(st[0][1], W * 12 * 28 / 2)
    near(st[1][1], st[0][1] + 0.7 * (r.M_dc - st[0][1]))
    fm = continuous_prestress(sp, g)
    P, e, Ps = groups_prestress_at(g)(12.0)
    a = (P, e, Ps / P, SEC, r, 40, 250, 2, secondary_moment_at(fm, sp, 12.0), secondary_shear(fm, sp, 12.0, "R"))
    each = [shear_section_TW(*a, states=[q]).Av_s_req for q in st]
    near(shear_section_TW(*a, states=st).Av_s_req, max(each))


def test_scan_starts_at_half_depth_and_needs_section():
    sp, g = _systems()["two"]
    fm = continuous_prestress(sp, g)
    args = (sp, groups_prestress_at(g), fm, W, 20, 2, 2100, 1329, 40, 250, 2, 397.4)
    rows, _ = cont_shear_design_scan(*args, step=4.0, sec=SEC)
    near(rows[0].x, 1.05)
    assert {r.governs for r in rows} == {"Vci", "Vcw"}
    try:
        cont_shear_design_scan(*args)
    except ValueError:
        return
    raise AssertionError("沒給斷面應該報錯")


def test_golden_sections_match_independent():
    """golden_answers.json 的 15 個抗剪斷面，用獨立算法重算（1% 以內）。"""
    root = os.path.dirname(HERE)
    p = next(q for q in (os.path.join(root, "golden_answers.json"), os.path.join(os.path.dirname(root), "golden_answers.json")) if os.path.exists(q))
    with open(p, encoding="utf-8") as f:
        rows = json.load(f)["shear_vci_sections"]
    sysm = _systems()
    assert len(rows) == 15
    for r in rows:
        x = r["x"]
        if r["case"] == "simple":
            sp, X, P = [40.0], [0, 0], 23700.0
            e, Ps = 4 * 1109 * x * (40 - x) / 1600, P * 4 * 1.109 / 40 * (1 - x / 20)
        elif r["case"] == "m2_side":
            sp, X, P, e, Ps = [40.0, 40.0], [0, 21250.0, 0], 15000.0, -400.0, 0.0
        else:
            sp, g = sysm[r["case"]]
            X = continuous_prestress(sp, g).X
            P, e, Ps = groups_prestress_at(g)(x)
        b = ind.section(sp, x, W, 20, 2, P, e, Ps, X, (SEC.A, SEC.I, SEC.yb, SEC.h), 40, 250, 2)
        for k, v in (("Vu_kN", b["Vu"]), ("Vcw_kN", b["Vcw"]), ("Vci_kN", b["Vci"])):
            near(r[k], v, 0.01)


if __name__ == "__main__":
    for _n, _f in list(globals().items()):
        if _n.startswith("test_"):
            _f()
            print("ok", _n)
