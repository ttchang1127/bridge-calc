"""回歸測試：40m 參考橋（台灣 HS20-44、2 設計車道、8組×19股最小設計）黃金答案。

黃金答案來源（知識庫，2 車道修正後自洽）：
  算例_40m參考橋活載基準統一 / 算例_後張箱梁服務性應力驗算 / 算例_40m參考橋載重組合。
執行：`pytest`，或 `python test_reference_bridge.py`（無 pytest 亦可，會印重現摘要）。
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from bridgecalc import (Section, Tendon, compute_losses, combinations,
                        lane_live_load, stresses, Pe_min_zero_tension, allowables,
                        shear_web, phiVn, Av_s_min_TW, flexural_strength,
                        deflection_analysis, il_moment_peak, il_shear_simple,
                        abs_max_moment, lane_moment_simple, hl93_per_lane_moment,
                        moment_envelope_simple, taiwan_per_lane_moment, taiwan_per_lane_shear,
                        taiwan_impact, taiwan_truck_moment, taiwan_lane_moment,
                        taiwan_truck_shear, max_moment_moving,
                        fatigue_check, stirrup_fatigue,
                        torsion_check, slab_flexure, As_min_slab, temp_gradient_AASHTO,
                        bearing_check, anchorage_check, spiral_local_bearing, expansion_joint,
                        ThermalBand, self_equilibrating_stress, thermal_service_check,
                        secondary_moment, primary_moment, flexural_strength_T, pier_service_stress,
                        tendon_profile, general_zone_burst, node_capacity, f_cu,
                        grout_qc_check, rebar_stress_limit, pc_fatigue_limit,
                        design_life, GROUT, batched_transfer, stage_stress,
                        transfer_tension_limit, variable_depth, cantilever_moment,
                        long_term_deflection, launching_cantilever_moment,
                        launching_span_moment, centric_prestress_required,
                        launching_bottom_stress, n_tendons, jacking_force, bearing_stress,
                        segment_weight, joint_min_prestress, joint_compression,
                        shear_key_design_capacity, shear_key_utilization, bonded_pt_ratio,
                        min_tendon_groups, required_drape, min_section_modulus_Sb,
                        duct_layout, duct_spacing_required,
                        parabolic_curv_segs, friction_angle, friction_at, friction_profile,
                        tendon_forces, assign_jack,
                        parabola_seg, cont_tendon_segs, TendonGroup, primary_moment_at,
                        continuous_prestress, taiwan_cont_live_moment, cont_moment_il,
                        cont_dl_moment, taiwan_lane_reduction, pier_cap_tendon_segs,
                        top_slab_tendon_check, section_from_dims, haunch_profile, ContFlex,
                        cont_support_moments_point, taiwan_cont_envelope, cont_shear_il,
                        cont_dl_shear, taiwan_cont_live_shear, taiwan_lane_shear, taiwan_cont_shear_at,
                        taiwan_rear_spacings, max_moment_moving, anchor_slip_loss,
                        pier_cap_tendon_force, gauss_integrate, friction_at, tendon_slip_loss,
                        segmented_tendon_force, segmented_friction_profile,
                        cont_shear_design_scan, groups_prestress_at, stirrup_max_spacing_TW,
                        STD_STIRRUP_SPACINGS)
from bridgecalc.influence import TW_HS20_AXLES, TW_HS20_SPACING, max_shear_moving
from bridgecalc import seismic as seis
from bridgecalc import retrofit as retro

import json
_eng = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_gp = next(p for p in (os.path.join(_eng, "golden_answers.json"),              # bridge_kb/計算引擎
                       os.path.join(os.path.dirname(_eng), "golden_answers.json"))  # bridge-calc/engine
           if os.path.exists(p))
with open(_gp, encoding="utf-8") as _f:
    golden = json.load(_f)

# ── 40m 參考橋輸入 ──
sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
ten = Tendon(n_tendons=8, strands_per=19, e=1109)   # 台灣 HS20-44 最小設計
M_DC, M_DW = 24800, 4000
M_LL_IM = lane_live_load(taiwan_per_lane_moment(40), 2, 1.0)   # HS20-44 2 車道 → 6,837


def _close(a, b, tol):
    assert abs(a - b) <= tol, f"{a:.2f} != {b:.2f} (±{tol})"


def test_live_load():
    _close(M_LL_IM, 6837, 5)


def test_losses_nonlinear_coupling():
    L = compute_losses(ten, sec, M_DC, M_DW)
    _close(L.fcgp, 8.60, 0.05)
    _close(L.ES, 28, 1)
    _close(L.creep, 94, 2)
    _close(L.loss_pct * 100, 20.1, 0.3)
    _close(L.fpe, 1115, 3)
    _close(L.Pe / 1e3, 23720, 50)        # kN


def test_combinations():
    c = combinations(M_DC, M_DW, M_LL_IM)
    # 手算：1.3×28,800＋2.171×6,837＝52,283（四捨五入）
    _close(c["Strength_TW"], 52283, 1)
    _close(c["Service_I"], 35637, 5)
    _close(c["Service_III"], 34270, 5)


def test_service_stress():
    L = compute_losses(ten, sec, M_DC, M_DW)
    M_serv = combinations(M_DC, M_DW, M_LL_IM)["Service_I"]
    st, sb = stresses(L.Pe, sec, ten.e, M_serv)
    _close(sb, -0.91, 0.06)              # 底緣全壓（HS20 較輕，餘裕大）
    _close(st, -6.87, 0.06)
    assert sb <= allowables.tension_full_prestress()      # 台灣零拉
    assert st >= allowables.comp_service(40)              # 頂緣壓 ≤ 0.6f'c


def test_pe_min_inverse():
    M_serv = combinations(M_DC, M_DW, M_LL_IM)["Service_I"]
    _close(Pe_min_zero_tension(sec, ten.e, M_serv) / 1e3, 22311, 50)


def test_design_adequate():
    L = compute_losses(ten, sec, M_DC, M_DW)
    M_serv = combinations(M_DC, M_DW, M_LL_IM)["Service_I"]
    assert L.Pe >= Pe_min_zero_tension(sec, ten.e, M_serv)     # 8組×19股（HS20）足夠


def _shear_D1():
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe
    return shear_web(Pe, sec, ten.e, 40, 250, taiwan_cont_shear_at([40], 1.05, "R", sec.A / 1e6 * 24.5, 20, 2), 40000)


def test_shear_D1():
    """D1 腹板抗剪（109.01 §8.20，h/2 斷面，每腹板）。期望值由 tests/shear_independent.py 獨立算出。"""
    s = _shear_D1()
    _close(s.Vu / 1e3, 2535.6, 1)        # 1.3[D+1.67(L+I)] ÷ 2
    _close(s.fpc, 4.684, 0.005)
    _close(s.Vp / 1e3, 1246.3, 1)
    _close(s.Vcw / 1e3, 2610.1, 2)
    _close(s.Vci / 1e3, 7643.0, 30)       # 軸重在斷面上，取左、右兩側較小者
    assert s.governs == "Vcw"
    _close(s.Vs_req / 1e3, 207.2, 3)
    _close(s.sigma1, 0.227, 0.005)       # AASHTO Service III、扣 V_p（參考）
    assert s.sigma1_ok


def test_shear_D16at250_passes():
    """D16@250 雙腳箍（Av/s=1.590）→ φVn＝0.9(2,610.1＋1.5896×420×1,680/1,000)＝3,358.5 > Vu 2,535.6。"""
    s = _shear_D1()
    Av_s = 397.4 / 250                   # D16 雙腳 @250mm
    cap = phiVn(s.Vc, Av_s, s.d)
    _close(cap / 1e3, 3358.5, 3)         # kN
    assert cap >= s.Vu                   # 通過
    assert Av_s >= Av_s_min_TW(40, 250)  # ≥ 最小箍筋


def test_flexure_M1():
    """M1 極限強度（8組×19股、台灣 HS20-44）：c/fps/Mn/CR。"""
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe
    Mu = combinations(M_DC, M_DW, M_LL_IM)["Strength_TW"]
    f = flexural_strength(ten, sec, fc=40, b_eff=8000, hf=250, dp=1880,
                          Mu_kNm=Mu, Pe=Pe, e=ten.e)
    # β1＝0.85−0.05×12.4/6.9＝0.7601
    _close(f.beta1, 0.7601, 0.0001)
    _close(f.c, 185, 2)
    assert f.in_flange                   # NA 在翼板內 → 矩形公式
    _close(f.fps, 1814.9, 0.2)
    _close(f.Mn, 69812, 1)             # kN·m
    _close(f.CR, 1.27, 0.01)
    assert f.phi == 0.95                 # 後拉法場鑄 (§8.14)，不依應變
    assert f.ok                          # φMn ≥ Mu 且 ≥ 1.2Mcr 下限


def test_flexure_21strand_HL93_alt():
    """★ 引擎可處理 HL-93 重載另案（8組×21、Mu=56,856）：Mn≈76,643、CR≈1.35。
    證明同一引擎兼容兩種載重基準（台灣 HS20-44 為黃金範例，HL-93 為對照）。"""
    ten21 = Tendon(8, 21, 1109)
    Pe21 = compute_losses(ten21, sec, M_DC, M_DW).Pe
    f = flexural_strength(ten21, sec, fc=40, b_eff=8000, hf=250, dp=1880,
                          Mu_kNm=56856, Pe=Pe21, e=1109)
    _close(f.fps, 1810.2, 0.2)  # f*su 手算值
    _close(f.Mn, 76643, 1)
    _close(f.CR, 1.28, 0.01)
    _close(f.c, 204, 2)


def test_influence_simple_span():
    """影響線（簡支 40m）：峰值 a(L−a)/L、卡車絕對最大、車道、每車道合成。
    ★ 此為 JS 網頁計算器的共用黃金答案（peak 10m 等）。"""
    _close(il_moment_peak(40, 20), 10.0, 0.01)    # 跨中峰值
    _close(il_moment_peak(40, 10), 7.5, 0.01)
    _close(il_shear_simple(40, 40, 40), 0.0, 0.01)  # 支承 V 影響線端值
    _close(taiwan_truck_moment(40), 2860, 5)      # 台灣 HS20-44 卡車絕對最大（設計基準）
    _close(taiwan_lane_moment(40), 2680, 5)       # 車道含集中載重 80
    _close(taiwan_per_lane_moment(40), 3418, 5)   # = loads 用的每車道
    _close(hl93_per_lane_moment(40), 5673, 5)     # HL-93 對照（影響線法仍支援）


def test_taiwan_hs20_live_load():
    """台灣 HS20-44 每車道活載（卡車或車道取大，衝擊 I=15.24/(L+38.1)）。"""
    _close(taiwan_impact(40), 0.195, 0.002)
    _close(taiwan_per_lane_moment(40), 3418, 5)    # 卡車 2860 控制（< HL-93 5673）
    _close(taiwan_per_lane_shear(40), 363, 3)      # 車道 304 控制（< HL-93 588）


def test_truck_both_directions():
    """軸組須雙向掃描（原向＋掉頭）。單向曾使短跨支承剪力低估至 9.8%、L/4 彎矩低估 1.8%。"""
    for L in (15, 20, 30, 38, 40, 45):
        _close(taiwan_truck_shear(L), 324 - 918 / L, 0.05)   # 後軸壓支承閉合解
    _close(taiwan_truck_shear(40), 301.1, 0.1)     # 40m：仍 < 車道 304 → 車道控制
    _close(taiwan_per_lane_shear(30), 359.1, 0.2)  # 30m：卡車控制（舊單向 326.9）
    _close(max_moment_moving(40, 10, (36.0, 144.0, 144.0), (0.0, 4.25, 8.5)), 2200.5, 0.5)  # L/4（舊單向 2160）
    _close(taiwan_truck_moment(40), 2860, 5)       # 絕對最大對稱，不受影響


def test_fatigue_P1():
    """疲勞 P1：鋼腱應力幅、混凝土壓疲勞、箍筋疲勞（@250 超→@150 過）。"""
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe
    fa = fatigue_check(sec, Pe, ten.e, M_perm_kNm=28800, dM_fatigue_kNm=3222, fc=40)
    _close(fa.dsig_ps, 12.6, 0.2)             # 鋼腱應力幅
    assert fa.ps_ok                            # ≤ 125
    _close(fa.sig_c_max, 6.59, 0.1)           # 混凝土壓疲勞（19股 Pe≈23,720，與原 P1 演算一致）
    assert fa.c_ok                             # ≤ 0.40f'c
    d250, ok250 = stirrup_fatigue(565, 250, 402, 1692)
    d150, ok150 = stirrup_fatigue(565, 150, 402, 1692)
    _close(d250, 208, 3)
    assert not ok250                           # @250 超限（近支承疲勞控制）
    _close(d150, 125, 3)
    assert ok150                               # @150 通過


def test_torsion_D2():
    """扭力 D2：箱梁 T_cr 極大、Tu 遠低於門檻 → 可免顯式扭設計但須閉合箍。"""
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe
    tr = torsion_check(sec, Pe, fc=40, Acp=23.1e6, pc=26200, Tu_kNm=1900)
    _close(tr.fpc, 4.68, 0.05)
    _close(tr.Tcr, 42367, 100)                 # 19股 Pe → 回到 D2 演算原值 42,380
    _close(tr.threshold, 9533, 30)
    assert tr.neglect                           # Tu 1,900 << 門檻 → 可忽略
    assert tr.need_closed_stirrup               # 箱梁恆需閉合箍


def test_transverse_D3():
    """橫向 D3：懸臂/跨中/墩面 RC 板撓曲 φMn ≥ Mu。"""
    _close(slab_flexure(105.8, 1571, 200, 40, 420).phiMn, 113.0, 0.5)   # 懸臂 D20@200
    _close(slab_flexure(133.8, 2172, 200, 40, 420).phiMn, 153.2, 0.5)   # 跨中 D22@175
    _close(slab_flexure(150.3, 2534, 200, 40, 420).phiMn, 176.6, 0.5)   # 墩面 D22@150
    assert slab_flexure(150.3, 2534, 200, 40, 420).ok
    _close(As_min_slab(40, 420, 1000, 200), 571, 2)


def test_temperature_T1():
    """溫度載重定義：Zone3 正梯度 18/5 → PC 箱梁負梯度 -5.4/-1.5（×-0.30）。"""
    g = temp_gradient_AASHTO(18.0, 5.0, True)
    _close(g["neg_T1"], -5.4, 0.05)
    _close(g["neg_T2"], -1.5, 0.05)
    assert g["gamma_TG"] == 0.5


def test_bearing_E1():
    """支承 E1（HS20 純化反力）：γ_S/σ_TL限值/形狀係數/穩定/H_m/上拔 全檢核。"""
    R_LL = 290 * taiwan_per_lane_shear(40) / 588          # HS20 支承活載反力 ≈179
    b = bearing_check(1440 + R_LL, 1440, R_LL, 40, 100, 550, 450, te=10, G_kgf=8)
    _close(b.gamma_s, 0.40, 0.01)
    _close(b.shape_S, 12.4, 0.1)                          # 形狀係數
    _close(b.sigma_TL, 6.54, 0.05)                        # R_max≈1,619（純化，舊 HL-93 為 6.99）
    _close(b.sigma_TL_limit, 10.99, 0.05)                # = 112 kgf/cm²（< 1.66GS=16.2）
    _close(b.H_m, 77.7, 0.5)                              # 水平力（算例 79，捨入）
    assert b.gamma_ok and b.sigma_ok and b.stability_ok and b.H_ok and b.no_uplift


def test_anchorage_F1():
    """錨碇 F1（8組×21、Pi=32,826）：Pu/Tburst/Fspall/剝落筋。"""
    a = anchorage_check(ten.Pi/1e3, 8, 260, 2100, 4)
    _close(a.Pu, 4453, 5)
    _close(a.sum_Tburst, 3902, 10)
    _close(a.Fspall, 356, 3)
    _close(a.As_spall, 1484, 5)         # <1548 → 4-D22（19股回到原配置）
    Pult, margin, ok = spiral_local_bearing(a.Pu, 2919, 8.47, 104044, 50, 380)
    _close(Pult, 5644, 5)               # 螺旋 D16@50 局部承壓
    assert ok and margin > 1.0          # Pult > Pu（餘裕 1.27）


def test_expansion_E2():
    """伸縮縫 E2：縮短量 29.4、最大開度 49.4、Strip Seal 75。"""
    j = expansion_joint(8.8, 12.6, 8.0, 20)
    _close(j.shortening, 29.4, 0.1)
    _close(j.g_max, 49.4, 0.1)
    assert j.joint_type == "Strip Seal 75mm"


def test_temperature_SE_T1():
    """T1 自平衡應力（斷面積分）：Tu/TL、σ_SE、負梯度底板 Service +2.00 超限（控制工況）。"""
    bands = [ThermalBand(0,300,3_000_000,11.5), ThermalBand(300,400,80_000,2.5),
             ThermalBand(400,1750,1_080_000,0), ThermalBand(1750,2000,1_375_000,0)]
    fibers = [("頂板頂",0,18.0), ("底板底",2000,0.0)]
    r = self_equilibrating_stress(bands, 1.26e12, 870, 2000, fibers)
    _close(r.Tu, 6.27, 0.02)
    _close(r.TL, 39.6, 0.2)
    _close(r.sigma_pos["頂板頂"], 1.80, 0.03)
    _close(r.sigma_pos["底板底"], -5.31, 0.03)
    _close(r.sigma_neg["底板底"], 1.59, 0.03)     # 負梯度底板轉為拉
    total, ok = thermal_service_check(r.sigma_neg["底板底"], 1.2, 0.5)
    _close(total, 2.00, 0.03)
    assert not ok                                  # +2.00 > 0（自含斷面/無預力的孤島保守值）


def test_temperature_integrated_T1():
    """★ T1 接線：config A 斷面 + 引擎服務性底緣（含預力）→ 熱應力被預力吸收 → 通過。
    證明孤島 illustration 的 +2.00（自含斷面 h=2000、σ_base 無預力）為保守假象。"""
    bands = [ThermalBand(0, 250, 11000*250, 12.58), ThermalBand(250, 300, 700*50, 6.08),
             ThermalBand(300, 400, 700*100, 2.5), ThermalBand(400, 1900, 700*1500, 0),
             ThermalBand(1900, 2100, 5800*200, 0)]
    r = self_equilibrating_stress(bands, sec.I, sec.h - sec.yb, sec.h,
                                  [("底板底", 2100, 0.0)], Ec=29700)
    _close(r.TL, 14.39, 0.2)                        # 配置A 頂板薄 → TL≪自含斷面 39.6
    _close(r.sigma_neg["底板底"], 0.21, 0.03)
    M_serv = combinations(M_DC, M_DW, M_LL_IM)["Service_I"]
    _, sb = stresses(compute_losses(ten, sec, M_DC, M_DW).Pe, sec, ten.e, M_serv)
    total, ok = thermal_service_check(r.sigma_neg["底板底"], sb, 0.5)
    _close(total, -0.80, 0.05)
    assert ok                                       # 接真實預力(底緣-0.91)後 → 全壓通過


def test_continuous_pier():
    """★ 連續梁（算例_連續梁次彎矩，2026-09-17 校正）：M2 以力法實算、頂板腱 e=646（y_t−75−50）、
    外力以 taiwan_cont_envelope 實算。M2 全長正彎矩 → 跨中不利、墩頂有利；全線服務性通過、中墩強度 CR≈1.05。"""
    g = golden["continuous_pier"]
    cb = -(950 + 80) / 20 ** 2
    bot = TendonGroup(23700, [parabola_seg(0, 40, 20, 950, cb), parabola_seg(40, 80, 60, 950, cb)])
    ct = (300 + 646) / 15 ** 2
    top = TendonGroup(12557, [parabola_seg(25, 40, 40, -646, ct), parabola_seg(40, 55, 40, -646, ct)])
    r = continuous_prestress([40, 40], [bot, top])
    _close(r.X[1], 17354, 1)
    assert r.X[0] == 0 and r.X[2] == 0
    _close(r.M2_at(20), r.X[1] / 2, 1e-6)              # 支承間直線
    _close(primary_moment_at([bot, top], 40), 10008, 1)  # 頂板腱在形心上 → 正彎矩
    _close(primary_moment_at([bot, top], 20), -22515, 1) # 跨中無頂板腱
    # 手算等效載重（底板腱）：w=8Pa/L²=122.06 上揚 → +wL²/8；端錨 +1,896 傳遞 −1/2；減 M1
    w = 8 * 23700 * 1.030 / 40 ** 2
    hand = w * 40 ** 2 / 8 - 23700 * 0.080 / 2 - 23700 * 0.080
    _close(continuous_prestress([40, 40], [bot]).X[1], hand, 0.5)
    _close(g["M2_pier_kNm"], r.X[1], 1)
    # 外力改引擎實算（taiwan_cont_envelope）：全線服務性通過；不計 M2 在墩頂偏保守（更壓）
    assert g["pier_service_sigma_bot_MPa"] > -18.0 and g["pier_service_sigma_top_MPa"] <= 0
    assert g["pier_service_sigma_bot_noM2_MPa"] < g["pier_service_sigma_bot_MPa"]
    assert g["span_max_sigma_bot_MPa"] <= 0 and g["span_max_sigma_top_MPa"] <= 0
    assert g["span_max_sigma_bot_MPa"] > g["span_max_sigma_bot_noM2_MPa"]     # M2 吃掉跨中壓應力餘裕
    Mu = g["pier_Mu_noM2_kNm"] - r.X[1]
    _close(Mu, g["pier_Mu_kNm"], 1)
    ft = flexural_strength_T(10640, 1860, 40, 1400, 200, 700, 1975, Mu)
    assert ft.flanged                          # NA 進腹板 → T 斷面
    _close(ft.c, 758.7, 0.2)                       # A_ps＝4 束×2,660＝10,640（原誤用 P_e/f_pe 反推 11,292）
    _close(ft.Mn, 31996.6, 0.2)
    assert ft.phi == 0.95                      # 後拉法場鑄 (§8.14)
    assert not ft.ok and abs(ft.CR - 0.92) < 0.01  # 計入 M2 後不通過：φMn/Mu≈0.92
    assert not flexural_strength_T(10640, 1860, 40, 1400, 200, 700, 1975, g["pier_Mu_noM2_kNm"]).ok
    # 對照：簡支跨中正彎矩同公式 → 矩形(翼板內)、CR>1
    fr = flexural_strength_T(21280, 1860, 40, 8000, 250, 700, 1880, 48965)
    assert not fr.flanged and fr.CR > 1


def test_cont_envelope_taiwan():
    """連續梁解析影響線＋台灣 HS20-44：閉合解獨立驗算。"""
    g = golden["cont_envelope_taiwan"]
    L = 40.0
    # 兩等跨、單位載重於 a：M_B = −a(L²−a²)/(4L²)
    _close(cont_moment_il([L, L], 40, 20), -20 * (L * L - 400) / (4 * L * L), 1e-9)
    _close(cont_dl_moment([L, L], 130.4, 40), -130.4 * L * L / 8, 1e-6)
    _close(cont_dl_moment([L, L], 130.4, 15), 9 / 128 * 130.4 * L * L, 1e-6)
    # 墩頂負彎矩車道：均布載滿兩跨（面積 −L²/8）＋2 個 80 kN 於兩跨最負縱距 −L/(6√3)
    lv = taiwan_cont_live_moment([L, L], 40)
    _close(lv.lane_neg, 9.4 * (-L * L / 8) + 2 * 80 * (-L / (6 * 3 ** 0.5)), 0.05)
    _close(lv.I_neg, taiwan_impact(40), 1e-12)               # 相鄰兩跨平均＝40（非全長 80）
    # 單跨退化為簡支
    _close(taiwan_cont_live_moment([L], 20).lane_pos, taiwan_lane_moment(40), 1e-6)
    # 三跨：負彎矩衝擊長度＝相鄰兩跨平均 35
    _close(taiwan_cont_live_moment([30, 40, 30], 30).I_neg, taiwan_impact(35), 1e-12)
    _close(cont_dl_moment([30, 40, 30], 10, 30), cont_dl_moment([30, 40, 30], 10, 70), 1e-9)
    assert taiwan_lane_reduction(2) == 1.0 and taiwan_lane_reduction(3) == 0.9 and taiwan_lane_reduction(5) == 0.75
    _close(lv.lane_neg, g["pier_lane_neg"], 0.01)


def test_pier_cap_tendon():
    """雙系統配束：墩頂局部腱＝算例頂板腱；頂板恰容一層；與全長腱合成的 M2 可疊加。"""
    g = golden["pier_cap_tendon"]
    pc = pier_cap_tendon_segs([40, 40], 15, 300, -646)
    _close(pc.segs[0].c, (300 + 646) / 225, 1e-12)
    _close(pc.segs[0].slope(40), 0.0, 1e-12)                 # 墩心斜率 0
    _close(pc.segs[0].e(25), 300, 1e-9)
    top = TendonGroup(12557, pc.segs)
    _close(continuous_prestress([40, 40], [top]).X[1], -4213, 1)   # 同算例頂板腱
    c75 = top_slab_tendon_check(2100, 1329, 250, -646, 4, 5100, 100, 75)
    assert c75.ok and c75.e_hi == c75.e_lo == -646                # 250＝75+100+75
    assert not top_slab_tendon_check(2100, 1329, 250, -700, 4, 5100, 100, 40).in_slab
    # 線性疊加：合成 M2 ＝ 各組 M2 之和
    tp = cont_tendon_segs([40, 40], 0, 1109, -600)
    full = TendonGroup(23724, tp.segs)
    _close(continuous_prestress([40, 40], [full, top]).X[1],
           continuous_prestress([40, 40], [full]).X[1] + continuous_prestress([40, 40], [top]).X[1], 1e-6)
    _close(g["dual_M2_pier_kNm"], continuous_prestress([40, 40], [full, top]).X[1], 0.1)
    assert pier_cap_tendon_segs([30, 40, 30], 20, 300, -600).lengths == [15.0, 15.0]   # ≤0.5×30


def test_variable_section_haunch():
    """變斷面：數值柔度於等斷面退化為閉合解；階梯 EI 與解析積分相符；加厚使墩頂吸引彎矩。"""
    dims = (11000, 250, 5800, 200, 350, 2, 2100)
    ref = section_from_dims(*dims)
    _close(ref.A, sec.A, 1)
    _close(ref.yb, 1329, 1)
    pr0 = haunch_profile([40, 40], *dims, 200, 8)          # 不加厚 → 走數值路徑
    tp = cont_tendon_segs([40, 40], 0, 1109, -600)
    g = [TendonGroup(23724, tp.segs)]
    _close(continuous_prestress([40, 40], g, stiff=pr0).X[1], continuous_prestress([40, 40], g).X[1], 1e-6)
    f1 = ContFlex([30, 40, 30], lambda x: 1.0)
    for p in (10, 35, 77):
        for a, b in zip(f1.support_moments_point(p), cont_support_moments_point([30, 40, 30], p)):
            _close(a, b, 1e-9)
    # 階梯 EI：墩兩側 c=8 m 內 EI 加倍、兩跨均布 w=10 → X = −∫M0·m/EI ÷ ∫m²/EI（多項式解析）
    L, c, k, w = 40.0, 8.0, 2.0, 10.0
    P4 = lambda x: w / (2 * L) * (L * x ** 3 / 3 - x ** 4 / 4)
    Q3 = lambda x: x ** 3 / (3 * L * L)
    num = (P4(L - c) - P4(0)) + (P4(L) - P4(L - c)) / k
    den = (Q3(L - c) - Q3(0)) + (Q3(L) - Q3(L - c)) / k
    step = ContFlex([L, L], lambda x: k if abs(x - 40) < c else 1.0, breaks=[32, 48])
    _close(step.support_moments_dist(lambda t: w)[1], -num / den, 1e-6)
    # 加厚：形心下移、I 增、墩頂恆載彎矩增大（剛度吸引＋自重）
    pr = haunch_profile([40, 40], *dims, 400, 8)
    assert pr.dyb(40) > 0 and pr.I_rel(40) > 1 and pr.bot_t_at(36) == 300
    e_h = taiwan_cont_envelope([40, 40], 124.0925, 20, 2, n_per_span=20, stiff=pr)
    assert e_h[20].M_dc < cont_dl_moment([40, 40], 124.0925, 40)
    _close(golden["variable_section_haunch"]["haunch_env_pier_M_dc"], e_h[20].M_dc, 0.1)


def test_cont_shear_taiwan():
    """連續梁剪力：IL＝彎矩 IL 之導數、DL 閉合解、單跨退化簡支、算例墩左抗剪（D16@250 不足）。"""
    sp, h = [40, 40], 1e-5
    fd = (cont_moment_il(sp, 10 + h, 30) - cont_moment_il(sp, 10 - h, 30)) / (2 * h)
    _close(cont_shear_il(sp, 10, 30, "R"), fd, 1e-6)
    _close(cont_shear_il(sp, 40, 20, "L"), (cont_moment_il(sp, 40, 20) - cont_moment_il(sp, 40 - h, 20)) / h, 1e-5)
    _close(cont_dl_shear(sp, 10, 40, "L"), -5 * 10 * 40 / 8, 1e-9)       # 內支承左側 −5wL/8
    _close(cont_dl_shear(sp, 10, 0, "R"), 3 * 10 * 40 / 8, 1e-9)         # 端支承 3wL/8
    lvS = taiwan_cont_live_shear([40], 0, "R")
    _close(lvS.truck_pos, taiwan_truck_shear(40), 0.01)
    _close(lvS.lane_pos, taiwan_lane_shear(40), 0.01)
    # 反力＝左右剪力差：單位載重於 p=20 時 B 墩反力 = V(40R) − V(40L)
    RB = cont_shear_il(sp, 40, 20, "R") - cont_shear_il(sp, 40, 20, "L")
    _close(RB, 20 / 40 + 20 * (40 ** 2 - 20 ** 2) / (4 * 40 ** 2) * 2 / 40, 1e-9)
    g = golden["cont_shear_taiwan"]
    assert g["case_Vu_design"] == g["case_Vu_neg"]                        # V2 於墩左有利 → 不折減
    _close(g["case_Vu_neg"], 1.3 * (g["case_V_dc"] - 20 * (5 * 40 / 8 - 1.05) + 1.67 * g["case_V_ll_neg"]), 0.05)
    c = g["case"]
    assert c["governs"] == "Vcw" and c["Vci_side"] == -1                  # 墩旁負彎矩側
    _close(c["Vp_kN"], abs(g["case_P_slope_kN"]) / 2, 0.01)               # 腱往墩頂上升，與 V_u 同號 → 有利
    assert g["case_phiVn_D16x2_s600_kN"] < abs(g["case_Vu_design"]) / 2 < g["case_phiVn_D16x2_s250_kN"]


def test_rear_axle_scan():
    """HS20-44 中後軸距 4.25～9.15：簡支恆為 4.25（與 influence.py 相同）；短跨連續梁墩頂由 9.15 控制。"""
    from bridgecalc.influence_cont import _ILCache, _truck_extremes, _GRID
    sp = taiwan_rear_spacings()
    assert sp[0] == 4.25 and sp[-1] == 9.15
    for L in (20.0, 30.0, 40.0):
        m = taiwan_cont_live_moment([L], L / 2)
        assert m.V_pos == 4.25
        _close(m.truck_pos, max_moment_moving(L, L / 2, TW_HS20_AXLES, TW_HS20_SPACING, 0.05), 1e-6)
        _close(taiwan_cont_live_shear([L], 0, "R").truck_pos, taiwan_truck_shear(L), 1e-6)
    lv = taiwan_cont_live_moment([15, 15], 15)
    c = _ILCache([15, 15])
    vals = [c.eta(15, k * _GRID) for k in range(int(round(30 / _GRID)) + 1)]
    fixed = _truck_extremes(vals, 30, (15, lambda p, sd: c.eta(15, p)), spacings=[4.25])
    assert lv.V_neg == 9.15 and lv.truck_neg < fixed[1] - 30      # 長軸距使兩後軸分落兩跨最負區


def test_simple_shear_h2():
    """簡支 h/2 斷面設計剪力：DL w(L/2−x)、車道 w(L−x)²/(2L)+P_V(L−x)/L、卡車＝max_shear_moving。"""
    g = golden["simple_shear_h2"]
    L, x = 40.0, 1.05
    w_dc = sec.A / 1e6 * 24.5
    _close(g["V_dc"], w_dc * (L / 2 - x), 1e-3)
    _close(g["lane"], 9.4 * (L - x) ** 2 / (2 * L) + 116 * (L - x) / L, 1e-3)
    _close(g["truck"], max_shear_moving(L, x), 0.5)            # 引擎 0.05 m 格點＋軸在斷面；簡支函式 0.1 m 步進
    _close(g["I"], taiwan_impact(L - x), 1e-6)                    # 衝擊長度＝至較遠支點
    ll = max(g["truck"], g["lane"]) * (1 + g["I"]) * 2
    _close(g["Vu_total"], 1.3 * (g["V_dc"] + g["V_dw"] + 1.67 * ll), 0.02)


def test_pier_cap_tendon_losses():
    """頂板腱逐點損失：滑移面積條件、雙端對稱、錨碇處滑移最大、墩頂不受滑移；精算後 CR 仍 ≥1。"""
    g = golden["pier_cap_tendon_losses"]
    for L_m, p in ((15, 5.0), (5, 5.0), (40, 2.0)):
        r = anchor_slip_loss(0, L_m, p, 6)
        area = gauss_integrate(lambda d: anchor_slip_loss(d, L_m, p, 6).dsigma, 0, L_m, [r.L_set], 0.01)
        _close(area, 6 * 195000 / 1000, 0.5)                      # ∫Δσ = Δa·Ep
    pc = pier_cap_tendon_segs([40, 40], 15, 300, -646)
    f = lambda x: pier_cap_tendon_force(pc, x, 1395.0, 10640, g["other"])
    _close(f(30).fpe, f(50).fpe, 1e-9)                            # 雙端張拉對稱
    assert f(25).slip > 150 and f(40).slip == 0 and f(10).P == 0
    _close(f(40).friction, 1395 * friction_at(15, 30, [(0, 15, 2 * 946 / 225 / 1000), (15, 30, 2 * 946 / 225 / 1000)], 0.25, 0.003, "start"), 1e-6)
    assert 0.90 <= g["pier_CR"] < 1.0 and g["M2_pier_kNm"] > golden["continuous_pier"]["M2_pier_kNm"]


def test_cont_shear_scan():
    """全長剪力掃描：最不利在跨度中段（V_ci 控制），不是墩旁；分區連續涵蓋全長且對稱；間距 ≤ 允許值；錨碇前後 V_p 驟變。"""
    g, gs = golden["cont_shear_scan"], golden["cont_shear_taiwan"]
    _close(g["worst_Av_s"], 0.8926, 2e-4)        # x＝12.02 m；期望值由 shear_independent.py 逐斷面算出
    _close(g["worst_x"], 12.021, 2e-3)
    assert g["worst_Av_s"] > gs["case"]["Av_s_req"]
    assert g["worst_governs"] == "Vci" and 0 < g["n_Vci"] < g["n_rows"]
    z = g["zones"]
    assert z[0][0] == 0 and z[-1][1] == 80
    assert all(abs(z[i][1] - z[i + 1][0]) < 1e-6 for i in range(len(z) - 1))
    for a, b in zip(z, reversed(z)):
        assert a[2] == b[2] and abs(a[0] - (80 - b[1])) < 0.02
    cb = -(950 + 80) / 20 ** 2
    bot = TendonGroup(23700, [parabola_seg(0, 40, 20, 950, cb), parabola_seg(40, 80, 60, 950, cb)])
    ct = (300 + 646) / 15 ** 2
    top = TendonGroup(12557, [parabola_seg(25, 40, 40, -646, ct), parabola_seg(40, 55, 40, -646, ct)])
    fm = continuous_prestress([40, 40], [bot, top])
    rows, _ = cont_shear_design_scan([40, 40], groups_prestress_at([bot, top]), fm, sec.A / 1e6 * 24.5, 20, 2,
                                     2100, 1329, 40, 250, 2, 397.4, step=2.0, sec=sec)
    for r in rows:
        assert r.s_pick is None or r.s_pick <= r.s_allow + 1e-9
        assert r.s_pick is None or r.s_pick in STD_STIRRUP_SPACINGS
        if r.halved:
            assert r.s_code_max == 300
    assert g["anchorR_Vp"] > 3 * g["anchorL_Vp"]
    s_max, halved, ok = stirrup_max_spacing_TW(0.34 * 40 ** 0.5 * 250 * 1512, 40, 250, 1512, 2100)
    assert halved and s_max == 300 and ok
    assert not stirrup_max_spacing_TW(0.67 * 40 ** 0.5 * 250 * 1512, 40, 250, 1512, 2100)[2]


def test_tendon_slip_full_length():
    """全長腱錨具滑移：slip_mm=0 與既有相同；雙端張拉對稱且跨中為 0（L_set<半長）；交錯張拉端部下降。"""
    g = golden["tendon_slip_G1"]
    fpj = 0.75 * 1860
    seg40 = parabolic_curv_segs(40, 1109)
    assert g["simple40_mid_unaffected"] and g["simple40_slip_mid"] == 0     # 驗證 compute_losses「跨中＝0」
    _close(tendon_slip_loss(0, 40, seg40, fpj, "both", slip_mm=6),
           tendon_slip_loss(40, 40, seg40, fpj, "both", slip_mm=6), 1e-9)   # 雙端對稱
    assert tendon_slip_loss(20, 40, seg40, fpj, "both", slip_mm=0) == 0     # 預設不計
    # 單端張拉：張拉端最大、遠端為 0（L_set < L）
    assert tendon_slip_loss(0, 40, seg40, fpj, "start", slip_mm=6) > 100
    assert tendon_slip_loss(40, 40, seg40, fpj, "start", slip_mm=6) == 0
    _close(tendon_slip_loss(1.5, 80, [(0, 80, 0.0)], fpj, "start", slip_mm=6),
           tendon_slip_loss(78.5, 80, [(0, 80, 0.0)], fpj, "end", slip_mm=6), 1e-9)
    assert g["cont80_drop_pct"] < -5 and g["cont80_Pe_pier_slip6_kN"] > g["cont80_Pe_x1_5_slip6_kN"]


def test_mid_anchor_G1():
    """中間錨碇段：分段後摩擦只在段內累積 → 80 m 超 20% 者降至 14%；段數再增受滑移限制。"""
    g = golden["mid_anchor_G1"]
    fpj = 0.75 * 1860
    tp = cont_tendon_segs([40, 40], 0, 1109, -600)
    cs = [(gg.x1, gg.x2, 2 * abs(gg.c) / 1000) for gg in tp.segs]
    assert g["one_seg_max_pct"] > 20 > g["two_seg_slip6_max_pct"]          # 超門檻 → 分段後合格
    assert g["three_seg_slip6_max_pct"] > g["two_seg_slip6_max_pct"] - 0.5  # 再分段幾無改善
    # 分段後段內對稱：中間錨碇兩側等距點損失相同
    a, b = (segmented_tendon_force(x, [0, 40, 80], cs, fpj, 1.0, 0.0, 0.25, 0.003, "both", 6) for x in (30, 50))
    _close(a.friction + a.slip, b.friction + b.slip, 1e-9)
    # 單段退化：anchors=[0, L] 與不分段相同
    one = segmented_tendon_force(20, [0, 80], cs, fpj, 1.0, 0.0, 0.25, 0.003, "both", 0)
    _close(one.friction / fpj, friction_at(20, 80, cs, 0.25, 0.003, "both"), 1e-12)
    # tendon_forces(anchors=…) 與逐點一致
    ts = [{"y": 300, "x": 0, "jack": "both"}]
    tf = tendon_forces(ts, 40, 80, cs, 1329, fpj, 2660, 0.0, 0.25, 0.003, 6, anchors=[0, 40, 80])
    _close(tf.per[0]["fpe"], g["pier_fpe_two_seg"], 0.1)


def test_secondary_moments_force():
    """力法 M2：Simpson 對齊折點為精確、吻合線形 M2≡0、三跨對稱、analyzer 預設與 IL 等效載重互驗。"""
    # 吻合鋼腱：e ∝ 兩跨連續梁均布載重彎矩圖（e=120x−4x²，墩頂 −1,600）→ M2 = 0
    conc = TendonGroup(20000, [parabola_seg(0, 40, 15, 900, -4.0), parabola_seg(40, 80, 65, 900, -4.0)])
    assert abs(continuous_prestress([40, 40], [conc]).X[1]) < 1e-6
    # Simpson 精確：n_sub=1 與 20 相同
    tp = cont_tendon_segs([40, 40], 0, 1109, -600)
    grp = [TendonGroup(23724, tp.segs)]
    _close(continuous_prestress([40, 40], grp, n_sub=1).X[1], continuous_prestress([40, 40], grp, n_sub=20).X[1], 1e-6)
    g = golden["cont_tendon_force_default"]
    r = continuous_prestress([40, 40], grp)
    _close(r.X[1], g["M2_pier_kNm"], 0.1)
    _close(r.X[1], 13937 * 23724 / 23307, 5)          # analyzer IL 等效載重法（μ=K=0）
    assert [round(v, 3) for v in tp.infl] == g["infl_m"]
    # 墩頂段頂點在墩心（斜率 0）、反曲點兩側斜率相等
    for x in tp.infl:
        sl = [s.slope(x) for s in tp.segs if abs(s.x1 - x) < 1e-9 or abs(s.x2 - x) < 1e-9]
        _close(sl[0], sl[1], 1e-9)
    # 三跨對稱
    tp3 = cont_tendon_segs([30, 40, 30], 0, 900, -500)
    r3 = continuous_prestress([30, 40, 30], [TendonGroup(20000, tp3.segs)])
    _close(r3.X[1], r3.X[2], 1e-6)
    # 端錨偏心 e_end≠0：M2 端點仍為 0（力法自動計入端錨彎矩）
    tpe = cont_tendon_segs([40, 40], -200, 1109, -600)
    re = continuous_prestress([40, 40], [TendonGroup(23724, tpe.segs)])
    assert re.M2_at(0) == 0 and re.M2_at(80) == 0


def test_moment_envelope():
    """彎矩包絡線（簡支 40m）：峰值≈絕對最大、兩端=0、拋物線狀。"""
    env = moment_envelope_simple(40)
    peak = max(m for _, m in env)
    _close(peak, 2863, 5)                        # 峰值 ≈ 絕對最大彎矩
    _close(env[0][1], 0.0, 1)                     # 端點(a=0) M=0
    _close(env[-1][1], 0.0, 1)                    # 端點(a=L) M=0
    mid = [m for a, m in env if abs(a - 20) < 0.1][0]
    assert mid >= max(m for a, m in env if abs(a - 10) < 0.1)  # 跨中 ≥ 1/4 點


def test_deflection_C2C3():
    """撓度/預拱（8組×19、Pe≈23,720、HS20-44）：LBR 91.3%、δ_LL 11.7、預拱 ~18。"""
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe
    w_LL = 56.7 * taiwan_per_lane_moment(40) / hl93_per_lane_moment(40)   # HS20 等效 ≈ 34.2
    d = deflection_analysis(40000, 29700, sec, w_DL=144, Pe=Pe, e=ten.e, w_LL=w_LL)
    _close(d.d_DL, 49.2, 0.2)
    _close(d.w_eq, 131.5, 0.5)
    _close(d.LBR * 100, 91.3, 0.3)
    _close(d.net_long_term, 12.8, 0.3)
    _close(d.d_LL, 11.7, 0.2)
    assert d.d_LL_ok                              # δ_LL ≤ L/800
    _close(d.camber, 18, 1)


def test_load_standard_drives_strand_count():
    """★ 證明載重標準決定配置：8組×19股 在 HL-93 2 車道（11,346）下底緣轉拉、
    Pe < Pe_min（故 HL-93 需增配 21 股）；台灣 HS20-44（6,837）下 19 股已全壓足夠。
    同一引擎、同一斷面，兩種載重標準給出不同的最小設計。"""
    M_HL93 = combinations(M_DC, M_DW, lane_live_load(5673, 2, 1.0))["Service_I"]   # 40,146
    L19 = compute_losses(ten, sec, M_DC, M_DW)        # ten 現為 19 股
    _, sb_hl93 = stresses(L19.Pe, sec, ten.e, M_HL93)
    assert sb_hl93 > 0                                            # HL-93 下底緣拉（19 股不足）
    assert L19.Pe < Pe_min_zero_tension(sec, ten.e, M_HL93)       # → HL-93 需 21 股
    _, sb_hs20 = stresses(L19.Pe, sec, ten.e, combinations(M_DC, M_DW, M_LL_IM)["Service_I"])
    assert sb_hs20 <= 0                                           # HS20-44 下底緣全壓（19 股足夠）


def test_friction_profile_G1():
    """摩擦損失沿長度分佈：張拉端配置決定每個斷面的 α 與路徑長。

    交叉驗證既有 G1 值：跨中（雙端）= friction_dual_mid 0.084、
    單端遠端 = friction_single_end 0.161——同一組 μ/K/a/L 由兩條路徑算出同值。
    """
    sg = parabolic_curv_segs(40, 1109)
    _close(sg[0][2], 8 * 1109 / (40 * 40 * 1000), 1e-9)       # κ = 8a/(L²·1000)
    _close(friction_angle(sg, 20, 40), 0.1109, 1e-4)          # 跨中累積 = θ_end
    _close(friction_angle(sg, 40, 40), 0.2218, 1e-4)          # 全長 = 2θ_end
    _close(friction_at(20, 40, sg, jack="both"), 0.0840, 5e-4)
    _close(friction_at(40, 40, sg, jack="start"), 0.1609, 5e-4)

    p = {jk: friction_profile(40, sg, jack=jk) for jk in ("both", "start", "end", "alt")}
    for jk in p:                                              # 跨中四配置同值（左右對稱）
        _close(p[jk].at_mid, 0.0840, 5e-4)
    _close(p["both"].at_start, 0.0, 1e-9)                     # 雙端：兩端都是張拉端
    _close(p["both"].at_end, 0.0, 1e-9)
    _close(p["both"].avg, 0.0426, 5e-4)
    _close(p["start"].at_end, 0.1609, 5e-4)                   # 單端：遠端損失最大
    _close(p["start"].at_start, 0.0, 1e-9)
    _close(p["end"].at_start, 0.1609, 5e-4)                   # 鏡像
    _close(p["start"].avg, p["end"].avg, 1e-9)
    _close(p["alt"].avg, p["start"].avg, 1e-9)                # 交錯＝半數各走一端，平均相同
    _close(p["alt"].at_start, 0.0805, 5e-4)                   # 但端部是兩者平均，不是 0 也不是 0.161
    assert p["both"].avg < p["alt"].avg                       # 雙端張拉最省
    assert p["both"].x_max == 20.0 and p["start"].x_max == 40.0


def test_friction_into_losses():
    """fric_ratio 接進 compute_losses：不傳＝原式，傳了就用該配置的損失率。"""
    base = compute_losses(ten, sec, M_DC, M_DW)
    sg = parabolic_curv_segs(40, 1109)
    same = compute_losses(ten, sec, M_DC, M_DW,
                          fric_ratio=friction_at(20, 40, sg, jack="both"))
    _close(same.Pe, base.Pe, 3e3)                             # 跨中雙端 ≡ 預設 α/x_ctrl 式
    far = compute_losses(ten, sec, M_DC, M_DW,
                         fric_ratio=friction_at(40, 40, sg, jack="start"))
    assert far.Pe < base.Pe                                   # 單端遠端損失大 → Pe 低
    _close(far.friction - base.friction,
           ten.fpj * (0.1609 - 0.0840), 2.0)                  # 差額＝損失率差×fpj


def test_tendon_forces_G1():
    """逐腱合成：總 Pe 與平均損失率等價，差別在合力位置。

    交錯端張拉時各腱損失不同：若交錯落在不同層（單列多層 → 序號＝層號），
    低層自起點、損失小、力大 → 合力下移；同層左右配對（多列）則垂直相消、
    只剩橫向偏心。全部同端張拉時各腱損失相同 → 兩者皆為 0。
    """
    sg = parabolic_curv_segs(40, 1109)

    def tf(rows, mode):
        jk = assign_jack(len(rows), mode)
        ts = [{"no": "T%d" % (i + 1), "y": rows[i][0], "x": rows[i][1], "jack": jk[i]}
              for i in range(len(rows))]
        return tendon_forces(ts, 10, 40, sg, sec.yb, 1395, 140 * 19, 180.0)

    A = [(-80, 0), (120, 0), (320, 0), (520, 0)]           # 單列四層
    B = [(150, -85), (150, 85), (290, -85), (290, 85)]     # 兩列兩層
    a, b, st = tf(A, "alt"), tf(B, "alt"), tf(A, "start")

    _close(a.Pe_total, a.Pe_avg_ratio, 1.0)                # 總力與平均損失率等價
    _close(b.Pe_total, b.Pe_avg_ratio, 1.0)
    _close(a.de, 5.10, 0.05)                               # 單列交錯 → 合力下移
    _close(a.x_eff, 0.0, 1e-9)
    _close(b.de, 0.0, 1e-9)                                # 同層配對 → 垂直相消
    _close(b.x_eff, -4.34, 0.05)                           # 但橫向偏心
    _close(st.de, 0.0, 1e-9)                               # 同端張拉 → 兩者皆 0
    _close(st.x_eff, 0.0, 1e-9)
    assert st.Pe_total > a.Pe_total                        # 全自起點在 L/4 損失較小

    assert assign_jack(4, "alt") == ["start", "end", "start", "end"]
    assert assign_jack(3, "both") == ["both"] * 3
    assert len(a.per) == 4 and a.per[0]["jack"] == "start"
    _close(a.per[0]["ratio"], friction_at(10, 40, sg, jack="start"), 1e-12)


def test_duct_layout_G1():
    """G1 管道實配：參考橋 8 組 / 2 腹板 / φ100 / 腹板 350。

    淨距規則直接決定排得下幾列，兩案並列：
    ・rule="tw"（台灣 §8.25.2 明文 max(40,1.5d_agg)=40，保護層 §8.25.1 的 40）
      → 可用寬 270、兩列兩層，e=1109 的最底層管外緣還有 100 mm ✓
    ・rule="od"（淨距再取 ≥孔道外徑=100，保護層取 PTBG 實務 75）
      → 可用寬 200、單列四層，同一配置的最底層管外緣落在梁底以下 130 mm ✗
    """
    d = duct_layout(8, 2, sec.yb - 1109, duct_od=100, web_t=350, cover=40,
                    s_v=40, d_agg=25, y_b=sec.yb, h=2100, rule="tw")
    assert duct_spacing_required(100, 25) == 40             # 預設 tw：骨材與 40 mm 控制
    assert duct_spacing_required(100, 25, "od") == 100      # od：孔道外徑控制
    assert (d.n_col, d.n_row) == (2, 2)
    _close(d.web_avail, 270, 0.1)
    _close(d.s_h, 70, 0.1)
    _close(d.pitch_v, 140, 0.1)
    _close(d.y_bot, 150, 0.1)
    _close(d.cover_bot, 100, 0.1)
    assert d.cover_ok and d.top_ok and d.fits
    _close(d.e_max, 1169, 0.5)

    ds = duct_layout(8, 2, sec.yb - 1109, duct_od=100, web_t=350, cover=75,
                     s_v=100, d_agg=25, y_b=sec.yb, h=2100, rule="od")
    assert (ds.n_col, ds.n_row) == (1, 4)
    _close(ds.cover_bot, -130, 0.1)
    assert not ds.cover_ok and not ds.fits
    _close(ds.e_max, 904, 0.5)
    _close(ds.e_max_point, 1204, 0.5)                       # 單點簡化上限（與規則無關）
    assert ds.e_max < ds.e_max_point


def test_duct_layout_pier_section():
    """墩頂斷面：腱在形心上方，控制的是頂緣保護層而非底緣。

    e_pier = −900（形心上方 900）使頂層管外緣穿出梁頂；可行下限由
    y_cgs ≤ h − cover − od/2 − (y_top − y_cgs) 反推。
    """
    d = duct_layout(8, 2, sec.yb + 900, duct_od=100, web_t=350, cover=40,
                    s_v=40, d_agg=25, y_b=sec.yb, h=2100, rule="tw")
    assert not d.top_ok and not d.fits                      # 穿出頂緣
    assert d.cover_ok                                       # 底緣反而很寬裕
    lim = sec.yb - 2100 + 40 + 50 + (d.y_top - d.y_cgs)
    _close(lim, -611, 0.5)
    ok = duct_layout(8, 2, sec.yb - lim, duct_od=100, web_t=350, cover=40,
                     s_v=40, d_agg=25, y_b=sec.yb, h=2100, rule="tw")
    _close(2100 - (ok.y_top + 50), 40, 0.5)                 # 恰落在頂緣保護層上
    assert ok.fits


def test_duct_layout_centroid_preserved():
    """實配形心必須恰等於分析用的 CGS——3D 畫多腱不得改變引擎在用的偏心 e。

    含餘數層（5 腱 / 2 列 → 2+2+1）；不對稱填充時平移量不是層距的整數倍。
    採 rule="od" 使 φ90 的淨距需求為 90，才排得出兩列的餘數情形。
    """
    for n, nw, wt, sv in ((8, 2, 350, 100), (5, 1, 500, 100), (12, 3, 600, 60), (7, 2, 450, 50)):
        d = duct_layout(n, nw, 260, duct_od=90, web_t=wt, cover=50, s_v=sv, d_agg=20, rule="od")
        ys = [y for y, c in d.rows for _ in range(c)]
        assert len(ys) == d.n_per_web
        _close(sum(ys) / len(ys), 260, 1e-6)              # 形心守恆
        assert d.rows[0][0] == min(ys) and d.rows[-1][0] == max(ys)
    d5 = duct_layout(5, 1, 260, duct_od=90, web_t=500, cover=50, s_v=100, d_agg=20, rule="od")
    assert [c for _, c in d5.rows] == [2, 2, 1]           # 由下往上逐層填滿


def test_duct_layout_checks():
    """三項構造檢核各自可獨立觸發，且 e_max 反推自洽（採 rule="od" 保守側，需求 100）。"""
    base = dict(duct_od=100, web_t=500, cover=75, d_agg=25, y_b=1329, h=2100, rule="od")
    wide = duct_layout(8, 2, 1329 - 1109, s_v=100, **base)
    assert wide.n_col == 2 and wide.n_row == 2            # 腹板加厚 → 兩列兩層
    _close(wide.s_h, 150, 0.1)

    loose = duct_layout(8, 2, 1329 - 1109, s_v=40, **base)
    assert not loose.s_v_ok                               # 40 < 需求 100
    assert loose.cover_ok                                 # 但層距變小 → 保護層反而過

    thin = duct_layout(8, 2, 1329 - 1109, s_v=100, duct_od=100, web_t=220,
                       cover=75, d_agg=25, y_b=1329, h=2100, rule="od")
    assert not thin.s_h_ok                                # 可用寬 70 < 管徑 100

    # e = e_max 時，最底層管外緣恰落在保護層上
    at_max = duct_layout(8, 2, 1329 - wide.e_max, s_v=100, **base)
    _close(at_max.cover_bot, 75, 0.5)

    tall = duct_layout(8, 1, 1329, s_v=100, duct_od=100, web_t=250,
                       cover=75, d_agg=25, y_b=1329, h=2100, rule="od")
    assert (tall.n_col, tall.n_row) == (1, 8)             # 薄腹板單列 → 8 腱疊 8 層
    assert not tall.top_ok                                # 疊高 1,400 → 頂層穿出斷面頂緣


def test_tendon_profile_G1():
    """G1 鋼腱線形（8組×21股 HL-93 KB敘述軌，對齊算例_鋼腱線形設計）：
    w_eq=8Pa/L²、LBR、θ_end=4a/L、R=L²/8a、單/雙端摩擦損失。
    w_DL=8(M_DC+M_DW)/L²=144 kN/m 與參考橋自洽。"""
    ten21 = Tendon(8, 21, 1109)                          # HL-93 增配股數
    Pe21 = compute_losses(ten21, sec, M_DC, M_DW).Pe
    w_DL = 8 * (M_DC + M_DW) * 1e6 / 40000 ** 2          # N/mm = 144
    g = tendon_profile(ten21.Pi, Pe21, a=1109, L=40000, w_DL=w_DL)
    _close(g.theta_end, 0.111, 0.001)
    _close(g.R / 1000, 180.3, 0.5)                       # m
    _close(g.w_eq_transfer, 181.9, 0.5)                  # kN/m
    _close(g.w_eq_service, 141.8, 0.5)
    _close(w_DL, 144.0, 0.1)
    _close(g.LBR_transfer, 1.263, 0.01)
    _close(g.LBR_service, 0.985, 0.01)
    _close(g.fric_single_end, 0.161, 0.002)             # 單端、遠端
    _close(g.fric_dual_mid, 0.084, 0.002)               # 雙端、跨中
    assert g.R_ok                                        # R 180m >> R_min 3m


def test_stm_F2():
    """F2 STM 端橫隔版 General Zone（參考橋 8組×19股，對齊算例_STM端橫隔版設計）：
    T_burst=0.25ΣP(1−a/h)、d_burst、爆裂鋼筋 As、主壓桿 β 等級、CCT 節點承壓。"""
    Pe = compute_losses(ten, sec, M_DC, M_DW).Pe       # ≈23,720 kN
    P_web = 14850e3                                     # 單腹板 4 組 × 3,713 kN
    r = general_zone_burst(P_web=P_web, a=1050, h=2100, e_anc=150,
                           Pe=Pe, Ac=sec.A, A_cs_strut=540000,
                           strut_force=12830e3, fc=40, fy=420)
    _close(r.sigma_pe, 4.68, 0.02)                      # Pe/Ac MPa
    _close(r.T_burst / 1e3, 1856, 5)                    # kN（單腹板）
    _close(r.d_burst, 900, 1)                           # mm
    _close(r.As_burst, 4911, 5)                         # mm²
    assert r.beta_strut_required == "confined"          # 主壓桿需 β=1.0 橫向束制
    assert r.strut_ok
    _close(f_cu(40, 0.80), 27.2, 0.1)                   # CCT 節點 f_cu
    _close(node_capacity(40, "CCT", 90000) / 1e3, 1714, 5)  # 節點 A φF_nn kN


def test_durability_N1():
    """N1 耐久性：灌漿驗收門檻（道示 17.6.6）、100年鋼筋應力限值（6.2.2/6.3.2）、
    PC疲勞 min(0.6Pu,0.75Py)、設計年限。standalone 卡，golden 取卡片 codified 限值。"""
    assert GROUT["w_c_max"] == 0.45 and GROUT["f28_min"] == 30.0
    assert GROUT["bleed_max_pct"] == 0.0 and GROUT["chloride_max_pct"] == 0.08
    assert grout_qc_check(0.40, 35, 0.0, 0.3, 0.05).all_ok            # 合格灌漿
    bad = grout_qc_check(0.50, 28, 1.0, 0.8, 0.10)
    assert (not bad.all_ok) and len(bad.failed) == 5                  # 全 5 項不合格
    assert rebar_stress_limit("常時") == 100.0
    assert rebar_stress_limit("疲勞_一般") == 180.0
    assert rebar_stress_limit("疲勞_床版翼緣") == 120.0
    _close(pc_fatigue_limit(1860, 1674), 1116.0, 0.1)                 # min(1116, 1255.5)
    assert design_life("AASHTO") == 75 and design_life("日本") == 100
    assert design_life("台灣") == (50, 100)


def test_construction_stage_H1H2():
    """H1/H2 施工階段（參考橋 8組×19股，對齊算例_40m參考橋施工階段應力歷程）：
    支架上施拉 M_sw=0 → 過平衡頂緣引張；全PT 超限、分批4組通過；脫架自重活化回壓。"""
    _close(transfer_tension_limit(32), 1.38, 1e-9)          # 上限控制（0.25√32=1.414 > 1.38）
    _close(transfer_tension_limit(25), 1.25, 1e-9)          # 上限以下仍為 0.25√f'ci
    s8 = batched_transfer(29700e3, 8, 8, sec, 1109, 32)        # S2 全 PT
    _close(s8.sigma_top, 1.86, 0.02)
    _close(s8.sigma_bot, -19.18, 0.05)
    assert (not s8.top_ok) and (not s8.bot_ok)                 # 頂拉超限、底壓亦超限 0.55f'ci=17.6（裁示0.55）
    s4 = batched_transfer(29700e3, 4, 8, sec, 1109, 32)        # S2 分批 4 組
    _close(s4.sigma_top, 0.93, 0.02)
    _close(s4.sigma_bot, -9.59, 0.05)
    assert s4.top_ok and s4.bot_ok                             # 分批解決（底 −9.59 < 17.6 ✓）
    s3 = stage_stress(29700e3, sec, 1109, 24800, 32)           # S3 脫架（自重活化）
    _close(s3.sigma_top, -3.96, 0.03)
    _close(s3.sigma_bot, -9.15, 0.03)
    assert s3.sigma_top < 0 and s3.sigma_bot < 0               # 全斷面回壓


def test_cantilever_H3():
    """H3 平衡懸臂（80+80m 變深連續梁，對齊算例_懸臂工法施工階段設計）：
    變深 h(x)、逐步懸臂彎矩 Σ(G·arm)+掛籃、長期下撓 δ(1+φ)。"""
    # 變深 h(x)=2.2+2.3(x/40)²，端點驗證
    _close(variable_depth(0, 4.5, 2.2, 40), 2.20, 0.001)    # 跨中 = h_mid
    _close(variable_depth(40, 4.5, 2.2, 40), 4.50, 0.001)   # 墩 = h_pier
    _close(variable_depth(20, 4.5, 2.2, 40), 2.775, 0.001)
    # 逐步懸臂彎矩（例中力臂：自重對 x=4、掛籃對墩 CL 40.5）
    w = [643, 599, 550, 497, 439, 385, 353, 341]
    a = [x - 4 for x in [6.75, 11.25, 15.75, 20.25, 24.75, 29.25, 33.75, 38.25]]
    _close(cantilever_moment(w, a), 61661, 40)              # 自重項（算例 61,625，累積捨入）
    _close(cantilever_moment(w, a, 800, 36.5), 90861, 40)   # +掛籃（力臂統一對 x=4；算例 90,825）
    # 長期下撓 δ(1+φ)
    _close(long_term_deflection(147, 2.0), 441, 1)


def test_launching_H4():
    """H4 推進 ILM（40m等跨等深，對齊算例_推進工法施工設計）：推進彎矩包絡、
    臨時置中預力(e=0)、底緣殘餘壓、束數、頂推力、滑動支承支壓。"""
    w, L, Lc = 120.0, 40.0, 14.0
    A, Zb = 4.870e6, 3.093e9
    _close(launching_cantilever_moment(w, Lc), -11760, 5)      # M⁻ 懸臂
    _close(launching_span_moment(w, L), 24000, 5)              # M⁺ 跨中
    Mpos = launching_span_moment(w, L)
    Pc = centric_prestress_required(Mpos, Zb, A, sigma_res=1.5)
    _close(Pc, 45094, 10)                                      # 算例公布 45,100
    assert n_tendons(Pc, 2510) == 18                           # ⌈45,094/2,510⌉
    _close(launching_bottom_stress(45100, A, Mpos, Zb), -1.50, 0.02)  # 底緣恰餘 1.5 壓
    _close(jacking_force(0.10, 120 * 200), 2400, 1)            # μ_s·W_total
    _close(bearing_stress(7200, 960000), 7.50, 0.02)           # 擴大後 < 8.38 ✓


def test_segmental_H5H6():
    """H5 預鑄節塊 + H6 接縫（對齊算例_預鑄節塊工法施工設計 / 算例_節塊接縫設計）：
    節塊重、拼裝期接縫壓、剪力鍵設計承載與 LS3 驗核、黏結 PT 比例。"""
    # H5（40m SBS，Ac=4.20m²）
    _close(segment_weight(4.20, 2.5, 25), 262.5, 0.5)              # 26.3t ≤ 30t
    _close(joint_min_prestress(4.20e6), 882, 1)                   # 0.21×Ac
    _close(joint_compression(4 * 480, 4.20e6), 0.457, 0.003)      # 4 束置中 PT
    # H6（80m BCM，Ac=2.85m²，道示 V_fuk·ξ 法）
    _close(joint_min_prestress(2.85e6), 598.5, 1)
    Vkey = shear_key_design_capacity(350, 0.439)                  # 台形鍵
    _close(Vkey, 153.65, 0.2)
    _close(shear_key_utilization(2850, 20, Vkey), 0.93, 0.01)     # (V_sd/20鍵)/V_key
    _close(bonded_pt_ratio(14000, 42500), 0.329, 0.003)          # ≥0.30 ✓


def test_design_inverse():
    """階段 4 反解設計庫：設計=驗算之逆，閉環對齊 40m 參考橋（純 Python 零相依）。"""
    Pe_min = Pe_min_zero_tension(sec, ten.e, combinations(M_DC, M_DW, M_LL_IM)["Service_I"])
    L = compute_losses(ten, sec, M_DC, M_DW)
    assert min_tendon_groups(Pe_min, 19, L.fpe) == 8          # 反解組數 = 實際 8 組（閉環）
    Pe21 = compute_losses(Tendon(8, 21, 1109), sec, M_DC, M_DW).Pe
    w_DL = 8 * (M_DC + M_DW) * 1e6 / 40000 ** 2
    _close(required_drape(0.985, w_DL, 40000, Pe21), 1109, 2)  # 反解垂度 = e_m（閉環）
    M_serv = combinations(M_DC, M_DW, M_LL_IM)["Service_I"]
    Sb_min = min_section_modulus_Sb(L.Pe, sec.A, ten.e, M_serv, 0.0)
    assert sec.Sb >= Sb_min                                    # 實際斷面足夠（Sb ≥ Sb_min）
    _close(Sb_min / 1e9, 1.992, 0.01)                          # 與 Pe_min 為 σ_b=0 同式對偶


def test_seismic_S1_falloff():
    """S1 落橋防止：min N_L(式8-10)、u_G、L_N 需求。對齊算例_落橋防止系統設計。"""
    _close(seis.min_falloff_length(40, 10, 0), 70.0, 0.01)      # (50+10+10)·1 = 70cm
    _close(seis.min_falloff_length(40, 10, 30), 77.88, 0.01)    # 斜角修正 (1+30²/8000)
    _close(seis.ground_relative_displacement("第二類", 5000, 1.2), 22.5, 0.01)  # ε_G·Le·ratio
    _close(seis.required_falloff_length(70, 15, 22.5), 70.0, 0.01)  # max(70,37.5)=min N_L 控制
    _close(seis.restrainer_yield_strength(1800), 2700.0, 0.1)   # F_y=1.5·R_d


def test_seismic_S2_isolation():
    """S2 隔震等效線性化迭代收斂 + 表3-1 阻尼修正內插。對齊算例_隔震與消能設計。"""
    _close(seis.damping_correction_B1(0.15), 1.375, 1e-4)       # 表3-1 線性內插
    _close(seis.damping_correction_BS(0.15), 1.465, 1e-4)
    r = seis.isolation_design(8000, 400, 6000, 0.60)            # 剛性墩、一般工址
    _close(r.D_d * 1000, 221.2, 0.5)                            # 收斂設計位移
    _close(r.T_e, 2.030, 0.005)                                 # 有效週期
    _close(r.xi_e * 100, 14.75, 0.1)                            # 系統等效阻尼
    _close(r.V_b_secant, 1727, 2)                               # 式C7-3 = 式C7-4（剛性墩）
    _close(r.V_b_secant, r.V_b_bilinear, 1)
    assert r.iterations <= 10                                   # 快速收斂


def test_seismic_S3_ductility():
    """S3 橋墩韌性容量設計：M_p、V_u、圍束 ρ_s(式5-5/5-6)、間距/塑鉸長度。對齊算例_橋墩韌性耐震設計。"""
    _close(seis.overstrength_moment(3000), 3900, 0.1)           # M_p=1.3Mn
    _close(seis.capacity_shear(3900, 8), 487.5, 0.1)            # V_u=M_p/H
    _close(seis.rho_s_circular(280, 2800, 17671, 15394, 800000) * 100, 0.843, 0.005)  # 式5-6控制
    # 式5-6（軸力式）> 式5-5（幾何式）
    assert 0.12 * (280/2800) * (0.5 + 1.25*800000/(280*17671)) > 0.45 * (280/2800) * (17671/15394 - 1)
    _close(seis.confinement_spacing_limit(150, 3.6), 15.0, 0.01)   # min(15,37.5,21.6)
    _close(seis.plastic_hinge_length(150, 800), 150.0, 0.01)      # max(150,133,45)


def test_seismic_S5_liquefaction():
    """S5 液狀化土壤參數折減 D_E（表8-1 三級距×深度×R_s）。對齊公式卡_液狀化與基礎耐震。"""
    _close(seis.liquefaction_reduction_DE(0.3, 5, 0.2), 0.0, 1e-9)     # 第一級淺層鬆砂→參數設零
    _close(seis.liquefaction_reduction_DE(0.3, 5, 0.4), 1/6, 1e-6)     # 密砂折減較輕
    _close(seis.liquefaction_reduction_DE(0.3, 15, 0.2), 1/3, 1e-6)    # 深層(>10m)
    _close(seis.liquefaction_reduction_DE(0.5, 5, 0.2), 1/3, 1e-6)     # 第二級
    _close(seis.liquefaction_reduction_DE(0.8, 5, 0.4), 1.0, 1e-9)     # 第三級密砂不折減
    _close(seis.liquefaction_reduction_DE(1.2, 5, 0.2), 1.0, 1e-9)     # F_L≥1 不液化


def test_retrofit_shared_cracked():
    """R2/R4 同原梁 → 共用彈性開裂換算斷面 x₁（非極限應力塊）。JTG 二次受力核心。"""
    a = 6.667
    x1 = retro.cracked_na_depth(400, 750, 1964, a)
    _close(x1, 191.3, 0.2)                                     # √(A1²+B1)−A1
    Icr = retro.cracked_inertia(400, x1, 1964, 750, a)
    _close(Icr / 1e9, 5.021, 0.02)
    _close(retro.initial_concrete_strain(200, x1, 3.0e4, Icr), 2.54e-4, 2e-6)


def test_retrofit_R1_cfrp():
    """R1 碳纖維CFRP 抗彎（案②，式6-42）。對齊算例_碳纖維CFRP抗彎補強設計。"""
    epsf = retro.cfrp_allowable_strain(2, 2.4e5, 0.167, 0.0155)
    _close(epsf, 0.007, 1e-6)                                  # 0.007 絕對上限控制
    _close(retro.cfrp_km1(2, 2.4e5, 0.167), 0.8127, 1e-3)
    r1 = retro.cfrp_moment_capacity(400, 800, 750, 13.8, 0.0033, 1964, 330,
                                    100.2, 2.4e5, epsf, 0.0003)
    _close(r1.xi_fb, 0.249, 0.001)
    _close(r1.x, 147.9, 0.3)
    assert r1.case2                                            # x ≤ ξ_fb·h → 案②
    _close(r1.Mu_kNm, 539.4, 0.5)                              # +20%
    # n_f=1 不足（<520 需求）→ 須 2 層
    epsf1 = retro.cfrp_allowable_strain(1, 2.4e5, 0.167, 0.0155)
    r1a = retro.cfrp_moment_capacity(400, 800, 750, 13.8, 0.0033, 1964, 330,
                                     50.1, 2.4e5, epsf1, 0.0003)
    assert r1a.Mu_kNm < 520


def test_retrofit_R2_plate():
    """R2 外貼鋼板 抗彎（式6-26，鋼板降伏）。對齊算例_外貼鋼板抗彎補強設計。"""
    a = 6.667
    x1 = retro.cracked_na_depth(400, 750, 1964, a)
    Icr = retro.cracked_inertia(400, x1, 1964, 750, a)
    ec1 = retro.initial_concrete_strain(200, x1, 3.0e4, Icr)
    r2 = retro.plate_moment_capacity(400, 800, 750, 13.8, 0.0033, 1964, 330,
                                     800, 305, 2.06e5, x1, ec1)
    assert r2.plate_yields                                     # ε_sp 需求 ≫ f_sp
    _close(r2.sigma_sp, 305, 0.5)
    _close(r2.x, 161.6, 0.3)
    _close(r2.Mu_kNm, 609, 1)                                  # +36%（近 40% 上限）
    _close(retro.plate_dev_length(305, 800, 2.5, 200), 788, 1)  # l_p 式6-37


def test_retrofit_R4_enlargement():
    """R4 增大截面 抗彎（式6-2/6-3）。對齊算例_增大斷面補強設計。"""
    a = 6.667
    x1 = retro.cracked_na_depth(400, 750, 1964, a)
    Icr = retro.cracked_inertia(400, x1, 1964, 750, a)
    ec1 = retro.initial_concrete_strain(200, x1, 3.0e4, Icr)
    h0 = (1964 * 750 + 982 * 860) / 2946
    _close(h0, 786.7, 0.2)
    r4 = retro.enlargement_moment_capacity(400, 860, h0, 13.8, 0.0033, 1964, 330,
                                           982, 330, 2.0e5, x1, ec1)
    assert r4.added_bar_yields
    _close(r4.x, 176.1, 0.3)
    _close(r4.Mu_kNm, 679, 1)                                  # +52%（超鋼板 40% 上限）


# ── 沿長度的預力 P(x)：loss_profile ─────────────────────────────────
# compute_losses 是單點式（一個 fric_ratio 代表全長）；loss_profile 逐點算。
# 以下四項為互不相干的驗證路徑，任一條掛掉都代表實作有錯。

def _lp_setup():
    from bridgecalc.prestress import loss_profile, parabolic_e, udl_moment
    from bridgecalc.tendon_profile import parabolic_curv_segs
    L, a = 40.0, 870.0
    segs = parabolic_curv_segs(L, a)
    MDf = udl_moment(sec.A / 1e6 * 24.5, L)
    efn = parabolic_e(ten.e, ten.e - a, L)       # 端部 e 與垂度 a 自洽
    return loss_profile, L, a, segs, MDf, efn


def test_loss_profile_degenerates_to_compute_losses():
    """μ=K=0、slip=0、e 常數 → 每一點都應等於 compute_losses(fric_ratio=0)。

    這條鎖住的是「新式子沒有偷偷改變損失模型」——只是把它搬到逐點。
    """
    from bridgecalc.prestress import loss_profile, parabolic_e, udl_moment
    from bridgecalc.tendon_profile import parabolic_curv_segs
    L = 40.0
    segs = parabolic_curv_segs(L, 870.0)
    MDf = udl_moment(sec.A / 1e6 * 24.5, L)
    efn = parabolic_e(ten.e, ten.e, L)           # 刻意用常數 e 以對齊單點式
    lp = loss_profile(ten, sec, L, efn, MDf, segs, mu=0.0, K=0.0, slip_mm=0.0, n=20)
    # 只取**取樣點**（n=20 → 每 2 m 一點）比對：at() 在取樣點之間是線性內插，
    # 而 f_cgp 沿 x 是二次的（M_D 為二次），故非取樣點會有內插誤差（~0.02 MPa）。
    for xq in (0.0, 6.0, 20.0, 34.0, 40.0):
        p = lp.at(xq)
        c = compute_losses(ten, sec, MDf(xq), 0.0, fric_ratio=0.0)
        _close(p.fcgp, c.fcgp, 1e-9)
        _close(p.ES, c.ES, 1e-9)
        _close(p.creep, c.creep, 1e-9)
        _close(p.fpe, c.fpe, 1e-9)


def test_loss_profile_matches_tendon_forces():
    """與逐腱路徑 tendon_forces 交叉驗證：兩條獨立實作在同一 x 應給同一個 Pe。"""
    from bridgecalc.tendon_profile import tendon_forces
    loss_profile, L, a, segs, MDf, efn = _lp_setup()
    lp = loss_profile(ten, sec, L, efn, MDf, segs, mu=0.25, K=0.003,
                      jack="both", slip_mm=6.0, n=40)
    for xq in (0.0, 2.0, 10.0, 20.0):
        p = lp.at(xq)
        other = p.ES + p.creep + p.shrink + p.relax
        tl = [{"no": f"W-{i}", "y": sec.yb - p.e, "x": 0.0, "jack": "both"}
              for i in range(ten.n_tendons)]
        tf = tendon_forces(tl, xq, L, segs, sec.yb, ten.fpj,
                           ten.Aps / ten.n_tendons, other, 0.25, 0.003, slip_mm=6.0)
        _close(tf.Pe_total, p.Pe, 1e-3)


def test_loss_profile_slip_reaches_zero_beyond_set_length():
    """滑移損失應在影響長度 L_set 之外歸零，且端部最大。

    40 m 雙端張拉 L_set≈14.1 m < 半長 20 m —— 這正是 compute_losses 註解裡
    「錨具滑移跨中=0」那句假設的成立條件，這裡把它鎖成測試。
    """
    loss_profile, L, a, segs, MDf, efn = _lp_setup()
    lp = loss_profile(ten, sec, L, efn, MDf, segs, mu=0.25, K=0.003,
                      jack="both", slip_mm=6.0, n=40)
    assert lp.at(0.0).slip > 0
    assert lp.at(20.0).slip == 0.0                       # 跨中無滑移
    assert lp.at(0.0).slip > lp.at(5.0).slip > lp.at(10.0).slip
    _close(lp.at(0.0).slip, lp.at(40.0).slip, 1e-9)                      # 兩端對稱


def test_loss_profile_worst_section_moves_to_anchor_with_slip():
    """加入滑移後最不利斷面由跨中搬到端部——單點式（取跨中）看不到這件事。"""
    loss_profile, L, a, segs, MDf, efn = _lp_setup()
    lp0 = loss_profile(ten, sec, L, efn, MDf, segs, mu=0.25, K=0.003,
                       jack="both", slip_mm=0.0, n=40)
    lp1 = loss_profile(ten, sec, L, efn, MDf, segs, mu=0.25, K=0.003,
                       jack="both", slip_mm=6.0, n=40)
    _close(lp0.x_Pemin, 20.0, 1e-9)          # 無滑移：摩擦控制 → 跨中最小
    _close(lp1.x_Pemin, 0.0, 1e-9)           # 有滑移：端部最小
    assert lp1.Pe_min < lp0.Pe_min
    # 單點式（跨中）會高估端部的 Pe
    from bridgecalc.tendon_profile import friction_at
    c = compute_losses(ten, sec, MDf(L / 2), 0.0,
                       fric_ratio=friction_at(L / 2, L, segs, 0.25, 0.003, "both"))
    assert c.Pe > lp1.at(1.0).Pe



# ── 中間錨碇齒塊（blister）錨碇區設計 ────────────────────────────
# 對應 算例_外置PT補強_錨固齒塊中間錨碇設計（12φ15.2、P_s 1,764 kN）。

def _blister_ref():
    from bridgecalc.blister import blister_design
    return blister_design(Ps_kN=1764, Pu_kN=3000, Pd_kN=3000,
                          a_plate=200, b_plate=200, L_b=400, W_b=300, D_b=250,
                          A_bearing=60000, fci=35, f_cb=8.0, A_cb=40000,
                          alpha_deg=5, mu=1.0, fy=420, fsd=360, straight_have=400)


def test_blister_matches_worked_example():
    """四類配筋＋局部承壓皆對齊算例。"""
    d = _blister_ref()
    _close(d.bearing.f_b, 75.0, 0.05)              # 3.1 錨板承壓
    _close(d.bearing.f_b_allow, 25.4, 0.15)        # 算例把 √1.5 取 1.22，引擎用 1.2247
    assert not d.bearing.ok                        # 算例結論：不配螺旋筋不通過
    _close(d.burst.F_burst, 375.0, 0.05)           # 5.1 爆裂
    _close(d.burst.d_burst, 200.0, 0.05)
    _close(d.burst.As_burst, 992.0, 0.5)
    _close(d.tie.T_req, 441.0, 0.05)               # 5.2 Tie-back
    _close(d.tie.C_precomp, 320.0, 0.05)
    _close(d.tie.fs_allow, 248.0, 0.05)
    _close(d.tie.As, 488.0, 0.5)
    _close(d.tie.As_conservative, 1778.0, 0.5)
    _close(d.spall.F_spall, 60.0, 0.05)            # 5.3 剝裂（乘因數 P_u；2026-09-26 由 P_s 更正）
    _close(d.spall.As_spall, 158.7, 0.5)
    _close(d.face.V_int, 1757.0, 0.5)              # 5.4 介面剪力摩擦
    _close(d.face.As_vf, 4881.0, 1.0)
    assert d.governing == "介面剪力摩擦"            # 齒塊的配筋量由介面控制


def test_blister_interface_area_cap_catches_undersized_blister():
    """🔴 算例漏檢的一項：剪力摩擦有**面積上限**，配筋算得出來不代表做得到。

    算例齒塊 400×250＝100,000 mm²，介面剪力 1,757 kN → τ = 17.6 MPa，
    遠超上限 min(0.25f'c, 10.3) = 10.0 MPa。此時加多少鋼筋都沒用，只能加大齒塊。
    """
    d = _blister_ref()
    _close(d.face.tau, 17.57, 0.02)
    _close(d.face.tau_cap, 10.0, 1e-9)             # min(0.25×40, 10.3)
    _close(d.face.V_cap, 1000.0, 0.5)
    assert not d.face.area_ok                      # 介面面積不足
    _close(d.face.A_req, 175729, 5)                # 需 1.76 倍
    # 加大到 600×300 即通過（配筋量不變，變的是介面面積）
    from bridgecalc.blister import blister_design
    big = blister_design(Ps_kN=1764, Pu_kN=3000, Pd_kN=3000, a_plate=200, b_plate=200,
                         L_b=600, W_b=300, D_b=300, A_bearing=60000, fci=35,
                         f_cb=8.0, A_cb=40000, alpha_deg=5, mu=1.0, fy=420,
                         fsd=360, fc=40, straight_have=400)
    assert big.face.area_ok
    _close(big.face.As_vf, d.face.As_vf, 1e-9)     # 配筋需求完全沒變


def test_blister_physics_limits():
    """四個退化／極限情形——不是重算算例，是檢查式子在邊界仍有物理意義。"""
    from bridgecalc.blister import (blister_bursting, blister_interface_shear,
                                    blister_tieback, blister_local_bearing)
    # ① 錨板佔滿整個斷面（a=h）→ 力不擴散 → 爆裂力為 0
    _close(blister_bursting(3000, 400, 400).F_burst, 0.0, 1e-9)
    # ② 鋼腱與橋軸平行（α=0）→ 介面剪力＝全腱力；垂直（α=90°）→ 0
    _close(blister_interface_shear(1764, 0.0).V_int, 1764.0, 1e-9)
    _close(blister_interface_shear(1764, 90.0).V_int, 0.0, 1e-9)
    # ③ 既有預壓足以承擔全部 Tie-back 時 As 夾到 0（不得為負）
    t = blister_tieback(1764, f_cb=20.0, A_cb=40000)
    assert t.C_precomp > t.T_req and t.As == 0.0
    assert t.As_conservative > 0                   # 保守值不受抵扣影響
    # ④ 承壓影響面積很大時由 1.5·f'ci 上限接手
    b = blister_local_bearing(3000, 40000, 4e6, 35.0)
    assert b.capped and abs(b.f_b_allow - 1.5 * 35.0) < 1e-9


def test_blister_vs_deviator_magnitude():
    """齒塊 vs 轉向塊：介面剪力差一個數量級——這是齒塊配筋量大的主因。

    轉向塊只傳偏向力 P·sinα；錨碇齒塊傳完整 P·cosα。5° 時相差約 11 倍。
    """
    from bridgecalc.blister import blister_interface_shear
    from math import sin, radians
    Ps, al = 1764.0, 5.0
    V_anchor = blister_interface_shear(Ps, al).V_int
    V_deviator = Ps * sin(radians(al))
    assert V_anchor / V_deviator > 10
    _close(V_deviator, 153.8, 0.2)



# ── 施工階段體系轉換的潛變重分配 ──────────────────────────────
# M(∞) = M_I + λ(M_II − M_I)；M_I＝施工體系解、M_II＝最終體系解。

_SPANS = [40.0, 40.0]
_W_SBS = 5.065 * 24.5          # kN/m 自重


def test_staging_endpoint_moments_match_closed_form():
    """M_I／M_II 對閉合解：簡支跨中 wL²/8、連續墩頂 −wL²/8、連續跨中 wL²/16。"""
    from bridgecalc.staging import simple_span_dl_moment, span_by_span_dead_load
    L, w = 40.0, _W_SBS
    _close(simple_span_dl_moment(_SPANS, w, 20), w * L * L / 8, 1e-6)
    xs, m1, m2 = span_by_span_dead_load(_SPANS, w, 40)
    i_pier = min(range(len(xs)), key=lambda k: abs(xs[k] - 40))
    i_mid = min(range(len(xs)), key=lambda k: abs(xs[k] - 20))
    _close(m2[i_pier], -w * L * L / 8, 1e-3)
    _close(m2[i_mid], w * L * L / 16, 1e-3)


def test_staging_lambda_degenerates():
    """λ=0 → M_I；λ=1 → M_II。重分配式的兩個端點必須退化正確。"""
    from bridgecalc.staging import span_by_span_dead_load, creep_redistribution
    xs, m1, m2 = span_by_span_dead_load(_SPANS, _W_SBS, 40)
    r0 = creep_redistribution(xs, m1, m2, 0.0)
    r1 = creep_redistribution(xs, m1, m2, 1e6, method="dischinger")
    _close(r0.factor.lam, 0.0, 1e-12)
    _close(r1.factor.lam, 1.0, 1e-9)
    for i in range(len(xs)):
        _close(r0.pts[i].M_inf, m1[i], 1e-9)
        _close(r1.pts[i].M_inf, m2[i], 1e-6)


def test_staging_restraint_moment_is_linear_between_supports():
    """🔑 最強檢查：ΔM = λ(M_II − M_I) 是束制彎矩，不對應外載 → 支承間必為線性。

    M_I 與 M_II 是同一組載重的兩個平衡解，其差為自平衡的束制場，二階微分為零。
    只要任一側的彎矩算錯，這條就會掛掉。
    """
    from bridgecalc.staging import (span_by_span_dead_load, creep_redistribution,
                                    redistribution_is_linear)
    xs, m1, m2 = span_by_span_dead_load(_SPANS, _W_SBS, 40)
    for dphi in (0.5, 1.7, 3.0):
        for meth in ("trost", "dischinger"):
            r = creep_redistribution(xs, m1, m2, dphi, method=meth)
            assert redistribution_is_linear(r, _SPANS), f"{meth} Δφ={dphi} 非線性"
    # 反向驗證：竄改 M_I 後檢查必須抓得到（否則這條檢查形同虛設）
    bad = [v * 1.05 if 5 < x < 35 else v for x, v in zip(xs, m1)]
    assert not redistribution_is_linear(
        creep_redistribution(xs, bad, m2, 1.7), _SPANS)


def test_staging_two_methods_agree_to_first_order():
    """Trost 與 Dischinger 是同一物理的不同近似，小 Δφ 時一階一致。"""
    from bridgecalc.staging import redistribution_factor
    # 一階項相消 → 兩式差為 O(Δφ²)，且二階係數應為 (χ − ½)：
    #   Dischinger ≈ Δφ − Δφ²/2、Trost ≈ Δφ − χΔφ² → 差 ≈ (χ − ½)Δφ²
    # 驗 |D−T|/Δφ² → 0.3（χ=0.8），比「差很小」有力得多。
    for dphi in (0.01, 0.02, 0.05):
        t = redistribution_factor(dphi, chi=0.8, method="trost").lam
        d = redistribution_factor(dphi, chi=0.8, method="dischinger").lam
        _close(abs(t - d) / dphi ** 2, 0.8 - 0.5, 0.03)
    # 實務範圍 Dischinger 偏大
    assert (redistribution_factor(1.7, method="dischinger").lam
            > redistribution_factor(1.7, method="trost").lam)
    # Trost 在 Δφ 過大時逸出 [0,1] → valid=False（不是靜默給錯答案）
    assert not redistribution_factor(10.0, chi=0.8, method="trost").valid


def test_staging_earlier_continuity_gives_more_redistribution():
    """🔴 與直覺相反：決定 λ 的是**剩餘**潛變 Δφ，故越早合龍墩頂負彎矩越大。"""
    from bridgecalc.staging import timing_sensitivity
    rows = timing_sensitivity(2.0, [("早", 0.25), ("常規", 0.55), ("晚", 1.35)],
                              0.0, -_W_SBS * 40 * 40 / 8)
    assert rows[0].lam > rows[1].lam > rows[2].lam
    assert abs(rows[0].M_pier) > abs(rows[2].M_pier)   # 早合龍墩頂更不利


def test_staging_span_by_span_worse_at_midspan():
    """逐跨施工把不利處從墩頂搬到跨中：跨中 M(∞) **大於**連續體系值。"""
    from bridgecalc.staging import span_by_span_dead_load, creep_redistribution
    xs, m1, m2 = span_by_span_dead_load(_SPANS, _W_SBS, 40)
    r = creep_redistribution(xs, m1, m2, 1.7, 0.8, "trost")
    mid, pier = r.at(20.0), r.at(40.0)
    assert mid.M_inf > mid.M_II          # 跨中比連續值大（保留部分簡支正彎矩）
    assert abs(pier.M_inf) < abs(pier.M_II)   # 墩頂比連續值小
    _close(mid.M_inf / mid.M_II, 1.28, 0.01)
    _close(pier.M_inf / pier.M_II, 0.72, 0.01)


def test_staging_prestress_M2_generated_by_creep():
    """先簡支張拉時 M₂≡0（靜定），連續後由潛變生成 λ·M₂,cont。"""
    from bridgecalc.staging import prestress_M2_redistribution
    from bridgecalc.continuous import (cont_tendon_segs, TendonGroup,
                                       continuous_prestress)
    from bridgecalc.staging import simple_span_tendon_segs
    # 簡支時張拉 → 各跨自己的拋物線；M₂,cont 應等於閉合解 P·a
    cp = continuous_prestress(_SPANS, [TendonGroup(P=23725.0,
                                                   segs=simple_span_tendon_segs(_SPANS, 1109.0))])  # P 為 kN
    xs = [float(i) for i in range(81)]
    M2c = [cp.M2_at(x) for x in xs]
    r = prestress_M2_redistribution(_SPANS, xs, M2c, 1.7)
    _close(r.M2_pier_cont, 23725.0 * 1109.0 / 1000, 1e-6)   # 力法＝閉合解 P·a
    _close(r.M2_pier_inf, r.factor.lam * r.M2_pier_cont, 1e-9)
    assert 0 < r.M2_pier_inf < r.M2_pier_cont     # 介於「靜定 0」與「全連續」之間
    # Δφ=0（無潛變）時 M₂ 永遠是 0——簡支張拉的靜定性被保留
    r0 = prestress_M2_redistribution(_SPANS, xs, M2c, 0.0)
    _close(r0.M2_pier_inf, 0.0, 1e-12)



def test_staged_envelope_degenerates_and_governs():
    """體系轉換套進包絡：λ=0 兩狀態重合；λ=1 長期自重＝連續解；結果不會比一次成形寬鬆。"""
    from bridgecalc.staging import staged_envelope
    from bridgecalc.influence_cont import taiwan_cont_envelope
    rows = taiwan_cont_envelope(_SPANS, _W_SBS, 20.0, 2, 20)
    for s0 in staged_envelope(_SPANS, rows, _W_SBS, 0.0):
        _close(s0.M_dc_inf, s0.M_dc_I, 1e-9)
    for r, s1 in zip(rows, staged_envelope(_SPANS, rows, _W_SBS, 1.0)):
        _close(s1.M_dc_inf, r.M_dc, 1e-6)
    lam = 1.7 / (1 + 0.8 * 1.7)
    st = staged_envelope(_SPANS, rows, _W_SBS, lam)
    im = max(range(len(st)), key=lambda i: st[i].Mu_pos)
    assert st[im].gov_pos == "t1"                         # 跨中由剛合龍狀態控制
    assert st[im].Mu_pos > max(r.Mu_pos for r in rows)    # 比一次成形不利


def test_staged_envelope_positive_pier_moment_needs_gamma_min():
    """簡支時張拉 → 長期墩頂出現正彎矩；自重對正彎矩有利須取 0.90，否則嚴重低估。接頭另有 0.6Mcr 下限。"""
    from bridgecalc.staging import staged_envelope, simple_span_tendon_segs
    from bridgecalc.influence_cont import taiwan_cont_envelope
    from bridgecalc.continuous import TendonGroup, continuous_prestress
    rows = taiwan_cont_envelope(_SPANS, _W_SBS, 20.0, 2, 20)
    xs = [r.x for r in rows]
    ip = min(range(len(xs)), key=lambda i: abs(xs[i] - 40))
    cp = continuous_prestress(_SPANS, [TendonGroup(P=23725.0, segs=simple_span_tendon_segs(_SPANS, 1109.0))])
    M2 = [cp.M2_at(x) for x in xs]
    lam = 1.7 / (1 + 0.8 * 1.7)
    ok = staged_envelope(_SPANS, rows, _W_SBS, lam, M2=M2, ps_at_simple=True)
    o = ok[ip]
    assert o.gov_pos == "inf" and o.M_dc_inf < 0 and o.M_dw < 0        # 恆載為負彎矩，對正彎矩有利 → 取 0.90
    _close(o.Mu_pos, 0.90 * (o.M_dc_inf + o.M_dw) + 2.171 * o.M_ll_pos + o.M2_inf, 0.01)
    bad = staged_envelope(_SPANS, rows, _W_SBS, lam, M2=M2, ps_at_simple=True,
                          g_dc_min=1.25, g_dw_min=1.50)       # 一律用 γ_max 的錯誤做法
    assert bad[ip].Mu_pos < o.Mu_pos - 5000                    # 會嚴重低估墩頂正彎矩


def test_duct_size_check_area_ratio_and_table83():
    """§8.25.4 面積比、表 8.3 最大內徑；內外徑分離（表 8.3／PTI 4.4 皆為內徑）。"""
    from bridgecalc.tendon_profile import duct_size_check
    import math
    r = duct_size_check(19, 100.0)                       # 參考橋 19×15.2、φ100 內徑
    _close(r.ratio, math.pi * 100 ** 2 / 4 / 2660, 1e-9)
    _close(r.ratio, 2.953, 1e-3)
    assert r.area_ok and r.id_max_tw == 100.0 and r.id_ok
    assert not r.od_gt_id                                # 未給外徑＝把內徑當外徑
    assert not duct_size_check(19, 90.0, rule="pti_pull").area_ok   # 2.39 < 2.5
    assert duct_size_check(19, 90.0, rule="tw").area_ok             # 2.39 ≥ 2.0
    assert not duct_size_check(19, 105.0).id_ok                     # 超過表 8.3
    w = duct_size_check(19, 100.0, 110.0)
    assert w.od_gt_id and abs(w.wall - 5.0) < 1e-9


def test_cont_envelope_gamma_min_where_dead_load_favorable():
    """恆載有利處取 γ_min：控制斷面不變，但反曲點附近正負彎矩反轉範圍擴大。"""
    from bridgecalc.influence_cont import taiwan_cont_envelope, factored
    rows = taiwan_cont_envelope([40.0, 40.0], _W_SBS, 20.0, 2, 20)
    at = lambda x: min(rows, key=lambda r: abs(r.x - x))
    p, m = at(40.0), at(20.0)
    _close(p.Mu_neg, 1.3 * p.M_dc + 1.3 * p.M_dw + 2.171 * p.M_ll_neg, 1e-6)   # 墩頂負：恆載不利
    _close(m.Mu_pos, 1.3 * m.M_dc + 1.3 * m.M_dw + 2.171 * m.M_ll_pos, 1e-6)   # 跨中正：恆載不利
    r28, r32 = at(28.0), at(32.0)
    assert r28.Mu_neg < 0 < 1.3 * r28.M_dc + 1.3 * r28.M_dw + 2.171 * r28.M_ll_neg  # 負彎矩區往跨內延伸
    assert r32.Mu_pos > 0 > 1.3 * r32.M_dc + 1.3 * r32.M_dw + 2.171 * r32.M_ll_pos  # 墩旁可能正彎矩
    _close(factored(-100.0, 0.0, 0.0, True), -90.0, 1e-12)
    _close(factored(-100.0, 0.0, 0.0, False), -130.0, 1e-12)


def test_staged_shear_restraint_constant_and_end_support_governs():
    """體系轉換的恆載剪力：束制剪力每跨常數；端支承由 t₁（簡支 wL/2）控制、大於連續。"""
    from bridgecalc.staging import staged_shear_row, simple_span_dl_shear
    from bridgecalc.influence_cont import taiwan_cont_shear_at
    lam = 1.7 / (1 + 0.8 * 1.7)
    dv = [lam * (r.V_dc - simple_span_dl_shear(_SPANS, _W_SBS, r.x, r.side))
          for r in (taiwan_cont_shear_at(_SPANS, x, "R", _W_SBS, 20, 2) for x in (1, 10, 20, 30, 39))]
    for v in dv:
        _close(v, dv[0], 1e-9)                      # 束制彎矩線性 → 束制剪力常數
    r = taiwan_cont_shear_at(_SPANS, 1.05, "R", _W_SBS, 20, 2)
    s = staged_shear_row(_SPANS, r, _W_SBS, lam)
    _close(s.V_dc_I, _W_SBS * (20 - 1.05), 1e-6)   # 簡支 w(L/2 − a)
    assert s.gov_pos == "t1" and s.Vu_pos > r.Vu_pos


def test_positive_moment_connection():
    """AASHTO 5.14.1.4.9a／.4：max(Mu⁺, 0.6Mcr)；梁齡 ≥ 90 天簡化取 1.2Mcr；Mcr 不計預力、f_r 0.63√f'c。"""
    from bridgecalc.staging import positive_moment_connection as pm
    import math
    r = pm(263.0, 3.287e12, 1329.0, 40.0, d=2020.0)
    _close(r.fr, 0.63 * math.sqrt(40), 1e-12)
    _close(r.Mcr, 0.63 * math.sqrt(40) * 3.287e12 / 1329 / 1e6, 1e-6)
    assert r.governs == "0.6Mcr" and abs(r.M_req - 0.6 * r.Mcr) < 1e-9
    s90 = pm(263.0, 3.287e12, 1329.0, 40.0, age_days=90)
    assert s90.governs == "1.2Mcr" and s90.M_req > r.M_req      # 簡化省計算不省鋼筋
    assert pm(8000.0, 3.287e12, 1329.0, 40.0).governs == "Mu+"
    assert pm(8000.0, 3.287e12, 1329.0, 40.0, age_days=89.9).governs == "Mu+"   # 門檻 90 天


def test_durability_cover_tw_ch12():
    """台灣第十二章保護層（表 12.2／12.5）：取 max(表列, §8.25.1 基本 40)。"""
    from bridgecalc.durability import durability_cover as dc
    assert dc("general", 50, "II", 0.45).table == 35 and dc("general", 50, "II", 0.45).required == 40
    assert dc("general", 50, "II", 0.42).table == 35          # 符合上限 0.45、0.50 兩列 → 取小
    assert dc("general", 50, "II", 0.50).table == 40
    assert dc("general", 50, "II", 0.55).table is None         # 超過最大水膠比
    assert dc("general", 100, "II", 0.40).required == 40 and dc("general", 100, "II", 0.45).required == 45
    assert dc("general", 50, "I", 0.45).table == 25            # 箱梁內部
    assert dc("salt", 50, member="橋面版頂層筋", zone="中度", wc=0.45).required == 50   # 唯一等於 5 cm 的情境
    assert dc("salt", 100, member="梁腹版外露面", zone="極嚴重", wc=0.40).required == 75
    assert not dc("salt", 50, member="梁腹版外露面", zone="嚴重", wc=0.45).wc_ok  # 表 12.4 上限 0.40


def test_duct_layout_side_margin():
    """最外側管側向餘裕：預設 0＝原行為；參考橋兩列配置只容 15 mm 額外餘裕。"""
    from bridgecalc.tendon_profile import duct_layout as dl
    a = dl(8, 2, 1329 - 1109, y_b=1329, h=2100)
    _close(a.cover_side, 40.0, 1e-9)                   # 餘裕為零：恰等於 cover
    b = dl(8, 2, 1329 - 1109, y_b=1329, h=2100, side_margin=15)
    assert b.n_col == 2 and abs(b.s_h - 40.0) < 1e-9 and abs(b.cover_side - 55.0) < 1e-9
    c = dl(8, 2, 1329 - 1109, y_b=1329, h=2100, side_margin=30)
    assert c.n_col == 1 and c.e_max < 1109             # 退成單列 → 排不下


def test_aashto_creep_and_exact_aaem():
    """AASHTO 5.4.2.3.2 ψ 各因數；嚴格 AAEM λ＝Δφ/(1+χφ(∞,t1))，不給 φ_r 時＝原近似。"""
    import math
    from bridgecalc.staging import (aashto_creep, staging_phi, redistribution_factor,
                                    box_volume_surface, timing_sensitivity_aashto)
    c = aashto_creep(math.inf, 7, 75, 150, 32)
    _close(c.ks, 1.0, 1e-12)                              # 1.45−0.0051·150＝0.685 → 下限 1.0
    _close(c.khc, 1.56 - 0.008 * 75, 1e-12)
    _close(c.kf, 35 / 39, 1e-12)
    _close(c.ktd, 1.0, 1e-12)
    _close(c.psi, 1.9 * 0.96 * 35 / 39 * 7 ** -0.118, 1e-12)
    _close(aashto_creep(28, 7, 75, 50, 32).ks, 1.45 - 0.0051 * 50, 1e-12)
    _close(aashto_creep(28, 7, 75, 150, 32).ktd, 28 / (61 - 0.58 * 32 + 28), 1e-12)
    # 不給 φ_r ＝ 原近似（golden 不變）
    _close(redistribution_factor(1.7).lam, redistribution_factor(1.7, phi_restraint=None).lam, 0)
    # t1＝t0：Δφ＝φ(∞,t1) → 嚴格＝近似
    sp = staging_phi(7, 7)
    _close(redistribution_factor(sp.dphi_sub, phi_restraint=sp.phi_load_t1).lam,
           redistribution_factor(sp.dphi_sub).lam, 1e-12)
    # 晚合龍：φ(∞,t1) > Δφ → 嚴格 λ 較小
    rows = timing_sensitivity_aashto(7, [28, 90], 0.0, -24818.5)
    assert all(r.phi_r > r.dphi and r.lam_exact < r.lam_approx for r in rows)
    assert rows[0].lam_exact > rows[1].lam_exact            # 越晚合龍 λ 越小
    # 箱內周長計 50% 使 V/S 變大
    assert box_volume_surface(11000, 250, 5800, 200, 350, 2, 2100) > \
        box_volume_surface(11000, 250, 5800, 200, 350, 2, 2100, 1.0)


def test_duct_layout_bundled_825_3():
    """§8.25.3 捆紮：窄腹板水平捆使排不下→排得下；寬腹板垂直捆小幅提高 e_max。"""
    from bridgecalc.tendon_profile import duct_layout_bundled as db
    best, c = db(8, 2, 1329 - 1109, web_t=350, y_b=1329, h=2100)
    assert best.bundle == "V" and abs(best.e_max - 1189) < 1e-6 and abs(c["none"].e_max - 1169) < 1e-6
    best3, c3 = db(8, 2, 1329 - 1109, web_t=300, y_b=1329, h=2100)
    assert not c3["none"].fits and c3["none"].e_max < 1109           # 不捆：單列排不下
    assert best3.bundle == "H" and best3.fits and best3.e_max > 1109  # 水平捆：兩列排得下
    assert best3.s_h == 0.0 and best3.n_col == 2
    # 每束 ≤ 3：同層並排數不超過 3
    b4, _ = db(12, 2, 1329 - 1109, web_t=600, y_b=1329, h=2100)
    assert all(cnt <= max(3, b4.n_col) for _, cnt in b4.rows)
    # 末層不滿時不另置中，列數維持 k（否則多出列座標）
    _, c5 = db(10, 2, 1329 - 1109, web_t=300, y_b=1329, h=2100)
    assert c5["H"].n_col == 2 and len(c5["H"].x_offsets) == 2
    # 捆紮不改變「淨距規則」本身：od 規則下 s_v 40 < 100 仍不可行
    bo, co = db(8, 2, 1329 - 1109, web_t=350, y_b=1329, h=2100, rule="od")
    assert not any(v.fits for v in co.values())


def test_duct_end_zone_825_3():
    """§8.25.3 端部 90 cm：回到 §8.25.2 間距；捆紮→展開逐管移位；排列可行性對偏心單調。"""
    from bridgecalc import end_zone_duct_check as ez, parabolic_e, duct_layout, duct_positions
    f = parabolic_e(1109, 0, 40)
    es = [f(x / 1000) for x in range(0, 901, 100)]
    assert abs(max(es) - 4 * 1109 * 0.9 * 39.1 / 1600) < 1e-9          # 97.6 mm
    r = ez(8, 2, es, 1329, 2100, web_t=300, bundle="H")
    assert r.fits and r.lay_hi.n_col == 1 and r.lay_hi.n_row == 4        # 端部不捆：單列 4 層
    # 手算：展開 y = −210,−70,70,210；水平捆 y = −70,−70,70,70、x = ∓50 → 1 號 (+50,−140)
    assert [(i, round(dx, 6), round(dy, 6)) for i, dx, dy in r.moves] == \
        [(1, 50.0, -140.0), (2, -50.0, 0.0), (3, 50.0, 0.0), (4, -50.0, 140.0)]
    ys = [m[2] for m in r.moves]                                         # 垂直次序不交叉
    pb = [y for _, y in duct_positions(duct_layout(8, 2, 1329 - es[-1], web_t=300))]
    assert pb == sorted(pb)
    r2 = ez(8, 2, es, 1329, 2100, web_t=350, bundle="V")
    assert r2.fits and r2.dx_max == 0.0 and abs(r2.dy_max - 20.0) < 1e-9  # 垂直捆只收層距 40→0
    # 移位後形心不變（兩排列都鎖回同一 CGS）
    assert abs(sum(ys)) < 1e-9
    # 端部偏心過大 → 以 §8.25.2 間距排不下
    bad = ez(8, 2, [1000, 1050], 1329, 2100, web_t=300)
    assert not bad.fits and bad.lay_hi.cover_bot < 40
    # 端部腹板加厚可救回
    assert ez(8, 2, [1000, 1050], 1329, 2100, web_t=300, web_t_end=350).fits
    # 不捆紮時無移位
    assert ez(8, 2, es, 1329, 2100).moves == []


def test_web_duct_A2():
    """腹板厚與管徑（AASHTO 參考）：0.4 比、最小腹板、b_v 扣除；台灣 §8.9.3 漸變 12 倍。"""
    from bridgecalc import web_duct_check as w, AASHTO_WEB_MIN
    a = w(350, 100, 2, 2100)
    assert a.ratio_ok and a.web_min == 300 and a.web_min_ok and not a.deep_note
    assert a.bv_grouted == 350 - 0.25 * 200 and a.bv_ungrouted == 350 - 0.5 * 200
    assert w(250, 100, 1).ratio_ok and not w(249, 100, 1).ratio_ok       # 100/250 恰 0.4 ✓，再薄即 ✗
    assert w(350, 100, 2, vertical_ducts=True).web_min == AASHTO_WEB_MIN["both"] == 380
    assert not w(350, 100, 2, vertical_ducts=True).web_min_ok
    assert w(350, 100, 2, h=2500).deep_note
    b = w(300, 100, 2, bundle="H", dt_change=-250)
    assert b.bundle_w == 200 and abs(b.bundle_ratio - 2 / 3) < 1e-12 and b.taper_min == 3000
    assert w(350, 100, 2).bundle_w is None and w(350, 100, 2).taper_min is None


def test_deviation_force_A4():
    """偏折力 F=P/R（AASHTO 5.10.4.3）、保護層抗拉脫 0.33√f'ci·d_c、最小過渡長度。"""
    from bridgecalc import deviation_force_check as dv, transition_radius as tr
    import math
    assert tr(50, 3000) == 3000 ** 2 / (4 * 50) and tr(0, 3000) == float("inf")
    Pu = 1.2 * 1395 * 19 * 140
    r = dv(Pu, 50, 140, 3000, 32, cover_side=40, cover_face=40)
    assert abs(r.F_out - Pu / tr(50, 3000)) < 1e-9 and abs(r.F_in - Pu / tr(140, 3000)) < 1e-9
    assert abs(r.F_res - math.hypot(r.F_out, r.F_in)) < 1e-9          # 兩平面向量相加
    assert abs(r.Vr_lat - 0.9 * 0.33 * math.sqrt(32) * (40 + 50)) < 1e-9   # d_c = 保護層 + od/2
    # 最小過渡長度代回恰好等號
    r2 = dv(Pu, 50, 140, r.Lt_min_lat, 32, cover_side=40, cover_face=40)
    assert abs(r2.F_out - r2.Vr_lat) < 1e-6 and r2.ok_lat
    r3 = dv(Pu, 50, 140, r.Lt_min_vert, 32, cover_side=40, cover_face=40)
    assert abs(r3.F_in - r3.Vr_vert) < 1e-6
    # 過渡越長越安全；Lt 加倍 → F 降為 1/4（R ∝ Lt²）
    assert abs(dv(Pu, 50, 140, 6000, 32, cover_side=40, cover_face=40).F_out - r.F_out / 4) < 1e-9
    # 無移位 → 無偏折力，R 無限大
    z = dv(Pu, 0, 0, 3000, 32, cover_side=40, cover_face=40)
    assert z.F_out == 0 and z.F_in == 0 and z.ok_lat and z.ok_vert and z.R_min_ok
    assert z.Lt_min_lat == 0 and z.Lt_min_vert == 0
    # 5.4.6.1：R < 6,000 要抓得到
    assert not dv(Pu, 50, 0, 1000, 32, cover_side=40, cover_face=40).R_min_ok
    assert dv(Pu, 50, 0, 3000, 32, cover_side=40, cover_face=40).R_min_ok
    assert r.s_max == 300.0                                            # min(3×100, 600)


def test_min_stirrup_TW_no_sqrt_term():
    """台灣最小腹板鋼筋只有 0.345·b′/fsy（§8.20.3 3.）；√f'c 項非台灣規範（2026-09-20 更正）。"""
    from bridgecalc import Av_s_min_TW as tw, Av_s_min_AASHTO as aa
    import math
    assert abs(tw(40, 250) - 0.345 * 250 / 420) < 1e-12
    assert tw(28, 250) == tw(80, 250)                       # 與 f'c 無關
    assert abs(aa(40, 250) - 0.083 * math.sqrt(40) * 250 / 420) < 1e-12
    assert aa(40, 250) > tw(40, 250)                        # AASHTO 較嚴，供並列參考
    # 原式（kgf 係數餵 MPa）約為明文值的 3.7 倍——確認已不再使用
    old = max(0.2 * math.sqrt(40) * 250 / 420, 0.35 * 250 / 420)
    assert old / tw(40, 250) > 3.5


def test_box_slab_thickness_TW():
    """§8.9.1／§8.9.2：PC 箱梁頂底板同為淨距/30；RC 底板 1/16 不可混用。"""
    from bridgecalc import box_slab_thickness_TW as f
    r = f(250, 200, 2400)
    assert r.top_req == 150 and r.bot_req == 140 and r.top_ok and r.bot_ok   # 下限控制
    w = f(250, 200, 6000)
    assert w.top_req == 200 and w.bot_req == 200 and w.bot_ok                # 淨距/30 控制
    assert not f(150, 150, 6000).top_ok
    assert f(250, 200, 2400, precast_or_pretensioned=True).bot_req == 130    # 預鑄／先拉例外
    assert w.rc_bot_req == 375                                               # RC 規則會多要求 87%
    assert f(250, 200, 2000).rc_bot_req == 140                               # RC 下限同為 14 cm


def test_adjacent_duct_A7():
    """相鄰疊放曲線管互推：F 隨 1/R、疊放累計、路徑一所需淨距、路徑二圍束筋量。"""
    from bridgecalc import adjacent_duct_radial_check as a
    import math
    Pu, Ps = 1.2 * 1395 * 19 * 140, 1115.0 * 19 * 140
    m = a(Pu, Ps, 180300, 2, 40, 32)
    assert abs(m.F_each - Pu / 180300) < 1e-9 and abs(m.F_stack - 2 * m.F_each) < 1e-9
    assert m.applies and m.spacing_ok and m.s_req == 0        # 大半徑：保護層即足夠
    t = a(Pu, Ps, 26500, 2, 40, 32)
    assert not t.spacing_ok and t.s_req > 40                  # 小半徑：40 不夠
    # s_req 代回恰好等號
    back = a(Pu, Ps, 26500, 2, t.s_req, 32)
    assert abs(back.F_each - back.Vr_between) < 1e-6
    # 圍束筋：服務力 × 疊放數 / (0.6f_y)
    assert abs(t.As_per_mm - (Ps / 26500 * 2) / (0.6 * 420)) < 1e-12
    assert t.fy_used == 420 and a(Pu, Ps, 26500, 2, 40, 32, fy=500).fy_used == 420   # f_y 上限 420
    assert t.tie_s_max == 300 and abs(t.As_per_tie - t.As_per_mm * 300) < 1e-9
    # 單層或直線段不適用
    assert not a(Pu, Ps, 26500, 1, 40, 32).applies
    assert not a(Pu, Ps, float("inf"), 2, 40, 32).applies


def test_stm_aashto_vs_aci():
    """AASHTO 2008 無 β_s 表：壓桿用 ε₁ 軟化式、節點 0.85/0.75/0.65·φf'c（與 ACI β 表不同）。"""
    from bridgecalc import (strut_fcu_aashto, strut_eps1, node_capacity_aashto,
                            node_capacity, f_cu, EPS_S_YIELD)
    import math
    # ε₁ 定義：α_s=45° → cot²=1
    assert abs(strut_eps1(0.0021, 45) - (0.0021 + 0.0041)) < 1e-12
    assert strut_eps1(0.0021, 30) > strut_eps1(0.0021, 60)          # 夾角越小越不利
    # f_cu 上限 0.85f'c：α_s→90° 且 ε_s→0 時逼近
    assert abs(strut_fcu_aashto(40, 0.0, 90) - 0.85 * 40) < 1e-9
    assert strut_fcu_aashto(40, EPS_S_YIELD, 45) < 0.85 * 40
    # 節點：CCC 兩制同值（0.85×1.00）、CCT 差 10%（0.75 vs 0.85×0.80＝0.68）
    assert abs(node_capacity_aashto(40, "CCC", 1e5) - node_capacity(40, "CCC", 1e5)) < 1e-6
    assert node_capacity_aashto(40, "CCT", 1e5) > node_capacity(40, "CCT", 1e5)
    assert abs(node_capacity_aashto(40, "CCT", 1e5) / node_capacity(40, "CCT", 1e5) - 0.75 / 0.68) < 1e-9
    assert abs(f_cu(40, 0.80) - 0.85 * 0.80 * 40) < 1e-9


def test_blister_stm_B1():
    """齒塊 STM：壓桿寬幾何、所需面積回推、局部區不適用一般區節點限值。"""
    from bridgecalc import blister_stm as bs, strut_fcu_aashto
    import math
    r = bs(3000, 3000, a_plate=200, b_plate=200, w_tie=150, theta_deg=45,
           web_t=200, fc=40, node_type="CCC", A_node=400 * 200)
    # w_s = l_b·sinθ + w_t·cosθ
    assert abs(r.w_s - (200 * math.sin(math.radians(45)) + 150 * math.cos(math.radians(45)))) < 1e-9
    assert r.b_eff == 200 and abs(r.A_cs - r.w_s * 200) < 1e-9        # 有效厚受腹板限制
    # 所需面積代回恰好等號
    back = bs(3000, 3000, a_plate=200, b_plate=200, w_tie=150, theta_deg=45,
              web_t=200, fc=40, node_type="CCC", A_node=r.A_n_req)
    assert back.node_ok_aashto and abs(back.phiFnn_aashto - 3000e3) < 1.0
    assert abs(r.A_cs_req * 0.70 * strut_fcu_aashto(40, 420 / 200000, 45) - 3000e3) < 1.0
    # 本案面積不足（與介面面積上限同一結論）
    assert not r.strut_ok_aashto and not r.node_ok_aashto
    # 夾角變小 → f_cu 降 → 需求面積增
    r30 = bs(3000, 3000, theta_deg=30, web_t=200, fc=40, node_type="CCC", A_node=400 * 200)
    assert r30.fcu_aashto < r.fcu_aashto and r30.A_cs_req > r.A_cs_req
    # A_node 未給時退回錨板×有效厚（局部區，僅供對照）
    assert bs(3000, 3000, web_t=200).A_n == 200 * 200


def test_pos_conn_detail_B2():
    """正彎矩接頭錨定：延伸鋼絞線應力式（無 d_b）、英制換算交叉驗算、對稱偶數支。"""
    from bridgecalc import (strand_stress_extended as ss, strand_length_required as slr,
                            pos_conn_strand, pos_conn_rebar)
    # Eq. 5.14.1.4.9c-1/-2：(ℓ−203)/0.840、/0.600
    assert abs(ss(600)[0] - 397 / 0.840) < 1e-9 and abs(ss(600)[1] - 397 / 0.600) < 1e-9
    assert ss(203)[0] == 0 and ss(100)[0] == 0          # 短於 203 不得計入
    # 英制 (ℓ−8)/0.228 ksi-in 換算：1/(0.228×25.4)×6.895 = 1/0.840
    import math
    assert abs(6.895 / (0.228 * 25.4) - 1 / 0.840) < 2e-4
    assert abs(6.895 / (0.163 * 25.4) - 1 / 0.600) < 2e-3
    # 反解長度代回一致
    assert abs(ss(slr(930, "strength"))[1] - 930) < 1e-9
    assert abs(ss(slr(930, "service"))[0] - 930) < 1e-9
    # 強度式應力恆大於服務式（0.600 < 0.840）
    assert ss(900)[1] > ss(900)[0]
    st = pos_conn_strand(5912.8, 1900, l_dsh=900, A_strand=140.0, projection=250)
    assert st.n_use % 2 == 0 and st.n_use >= st.n_req and st.ok and st.project_ok
    assert not pos_conn_strand(5912.8, 1900, 900, 140.0, projection=150).project_ok  # <200 mm
    rb = pos_conn_rebar(5912.8, 1900, ld=1200, dev_available=1500)
    assert rb.n_use % 2 == 0 and rb.ok and rb.dev_ok
    assert not pos_conn_rebar(5912.8, 1900, ld=1600, dev_available=1500).dev_ok
    # 同一 M_req 下，鋼絞線因設計應力較高而支數較少
    assert st.n_req < rb.n_req


def test_neg_conn_B5():
    """負彎矩接頭：強度配筋、1/3 延伸超過反曲點、服務拉應力限值（f'c 代 f'ci）。"""
    from bridgecalc import negative_moment_connection as nc, neg_top_tension_limit as lim
    import math
    r = nc(13563.0, 2000, 40000, bar_area=387.0, db=22.2, embed_beyond_PI=3000,
           sigma_top=3.2, fc=40)
    assert abs(r.As_req - 13563e6 / (0.9 * 420 * 0.9 * 2000)) < 1e-6
    assert r.n_use >= r.n_req and r.ok_strength
    # 5.11.1.2.3：max(d, 12db, 0.0625·淨跨)——本例淨跨項控制
    assert r.embed_req == max(2000, 12 * 22.2, 0.0625 * 40000) == 2500
    assert r.embed_ok and not nc(13563.0, 2000, 40000, embed_beyond_PI=2000).embed_ok
    assert r.n_one_third == math.ceil(r.n_use / 3)       # 至少 1/3
    # 深梁時 d 控制、短跨時 12db 控制
    assert nc(1000, 3000, 40000, db=22.2, embed_beyond_PI=1).embed_req == 3000
    assert nc(1000, 200, 3000, db=32.2, embed_beyond_PI=1).embed_req == 12 * 32.2
    # 5.14.1.4.6：f'c 代 f'ci；有握裹 0.63√f'c、無握裹 min(0.25√f'c, 1.38)
    assert abs(lim(40) - 0.63 * math.sqrt(40)) < 1e-9
    assert lim(40, False) == 1.38 and abs(lim(20, False) - 0.25 * math.sqrt(20)) < 1e-9
    assert nc(1000, 2000, 40000, sigma_top=5.0, fc=40, embed_beyond_PI=3000).service_ok is False
    # 無複合橋面板 → 梁間接頭為必須（5.14.1.4.8）
    assert nc(1000, 2000, 40000, composite_deck=False).connection_required
    assert not nc(1000, 2000, 40000).connection_required


def test_multi_stage_C1():
    """多階段逐跨施工：疊加原理自我驗證、λ 隨材齡遞增、簡化方向不可假設。"""
    from bridgecalc import (stage_moments_span_by_span as sm, multi_stage_redistribution as ms,
                            StageSpec, span_by_span_schedule as sch, AGE_GAP_LIMIT_DAYS)
    from bridgecalc.influence_cont import cont_dl_moment
    spans, w = [40.0, 40.0, 40.0], 40.4
    # 疊加原理：各跨貢獻總和 = 整體（連續體系）；簡支側 = wL²/8
    for x in (0.0, 10.0, 20.0, 40.0, 55.0, 80.0, 100.0, 120.0):
        pr = sm(spans, w, x)
        assert abs(sum(b for _, b in pr) - cont_dl_moment(spans, w, x)) < 1e-6
    assert abs(sum(a for a, _ in sm(spans, w, 20.0)) - w * 40 ** 2 / 8) < 1e-9
    # 排程：先建的跨在合龍時材齡最大 → 剩餘潛變最少 → λ 最小
    sched = sch(3, 120)
    assert sched[0][1] > sched[1][1] > sched[2][1]
    pairs = sm(spans, w, 40.0)
    st = [StageSpec(f"s{k}", t0, tc, mi, mii)
          for k, ((mi, mii), (t0, tc)) in enumerate(zip(pairs, sched))]
    r = ms(st)
    lams = [row[1] for row in r.rows]
    assert lams[0] < lams[1] < lams[2]
    # 逐跨施工墩頂 M_I = 0（各跨簡支）、M_II = 連續值
    assert abs(r.M_I_total) < 1e-9 and abs(r.M_II_total - cont_dl_moment(spans, w, 40.0)) < 1e-6
    # 🔴 簡化方向不可假設：本例單一 λ 比疊加更負；各階段同號時則相反
    assert r.M_single < r.M_total
    same = ms([StageSpec("a", 28, 268, -1000.0, -1500.0),
               StageSpec("b", 28, 148, -1000.0, -1500.0),
               StageSpec("c", 28, 28, -1000.0, -1500.0)])
    assert same.M_total < same.M_single
    # 便覽 §3.5.4 但書：材齡差 > 365 天
    assert not r.age_gap_warn and ms([StageSpec(f"s{k}", t0, tc, mi, mii)
        for k, ((mi, mii), (t0, tc)) in enumerate(zip(pairs, sch(3, 400)))]).age_gap_warn
    assert AGE_GAP_LIMIT_DAYS == 365


def test_deflection_limits_TW():
    """台灣撓度限值四情況與 RC 長期載重因素（§7.3.12／8.11.3／9.1.7／7.1.22 7.(4)，2026-09-24 NLM 核）。"""
    from bridgecalc import allowables as A
    from bridgecalc.deflection import deflection_analysis
    assert A.TW_DEFLECTION_DENOM == {"一般": 800, "市區人行": 1000, "懸臂": 300, "懸臂人行": 375}
    L = 40000.0
    assert abs(A.deflection_limit_TW(L) - 50.0) < 1e-9
    assert abs(A.deflection_limit_TW(L, "市區人行") - 40.0) < 1e-9
    assert abs(A.deflection_limit_TW(L, "懸臂") - L / 300) < 1e-9
    assert abs(A.deflection_limit_TW(L, "懸臂人行") - L / 375) < 1e-9
    # 🔴 §7.1.22 7.(4) b 之下限 1.6 不可漏：A's/As > 1.17 時即由下限控制
    assert A.long_term_factor_TW() == 4.0
    assert abs(A.long_term_factor_TW(False, 0.5) - 2.4) < 1e-9
    assert abs(A.long_term_factor_TW(False, 1.0) - 1.8) < 1e-9
    assert abs(A.long_term_factor_TW(False, 1.5) - 1.6) < 1e-9      # 3−1.8=1.2 → 下限
    assert A.long_term_factor_TW(False, 5.0) == 1.6                 # 永不低於 1.6
    # 預設仍為 L/800（既有行為與 golden 不受影響）
    r = deflection_analysis(L, 30000.0, sec, 40.4, 8e6, 750.0, 20.0)
    assert r.defl_case == "一般" and abs(r.d_LL_limit - 50.0) < 1e-9
    # 同一撓度在較嚴情況下可能翻為不通過
    strict = deflection_analysis(L, 30000.0, sec, 40.4, 8e6, 750.0, 20.0, defl_case="市區人行")
    assert strict.d_LL_limit < r.d_LL_limit and strict.d_LL == r.d_LL


def test_blister_spalling_factored():
    """剝裂力以乘因數力計（台 §8.21.3 4.(8)／AASHTO 5.10.9.3.2）；Tie-back 以未乘因數計。"""
    from bridgecalc.blister import blister_design, blister_spalling
    d = blister_design(Ps_kN=1764, Pu_kN=3000, Pd_kN=3000)
    assert abs(d.spall.F_spall - 0.02 * 3000) < 1e-9           # 乘因數 P_u
    assert abs(d.tie.T_req - 0.25 * 1764) < 1e-9               # 未乘因數 P_s
    assert abs(blister_spalling(3000).F_spall - 60.0) < 1e-9


def test_interface_shear_K_two_codes():
    """介面剪應力上限兩制：台灣 §7.3.6 4.(4)d 遠嚴於 AASHTO 5.8.4.1（2026-09-23 NLM 核）。"""
    from bridgecalc.blister import (K_INTERFACE_TW, K_INTERFACE_AASHTO,
                                    blister_interface_shear as bis)
    assert K_INTERFACE_AASHTO == (0.25, 10.3) and K_INTERFACE_TW == (0.20, 5.52)
    # 原文 56.2 kgf/cm² → 5.52 MPa（1 kgf/cm² = 0.0980665 MPa）
    assert abs(56.2 * 0.0980665 - 5.512) < 0.02
    # 預設仍為 AASHTO（golden 不得受影響）
    assert abs(bis(3000, 5, 1.0, 360, 0, 1.0, 400 * 250, 40).tau_cap - 10.0) < 1e-9
    tw = bis(3000, 5, 1.0, 360, 0, 1.0, 400 * 250, 40, *K_INTERFACE_TW)
    assert abs(tw.tau_cap - 5.52) < 1e-9
    # 🔴 B1 算例齒塊：AASHTO 上限 1,000 kN、台灣只有 552 kN（55%）→ 3,000 kN 需求更不足
    assert abs(tw.V_cap - 552.0) < 1.0 and not tw.area_ok
    # f'c 越高差距越大（台灣 K2 先觸頂）；f'c=28 時仍為 AASHTO 較寬
    for fc, ratio in ((28.0, 5.52 / 7.0), (40.0, 5.52 / 10.0)):
        a_ = min(K_INTERFACE_AASHTO[0] * fc, K_INTERFACE_AASHTO[1])
        t_ = min(K_INTERFACE_TW[0] * fc, K_INTERFACE_TW[1])
        assert abs(t_ / a_ - ratio) < 1e-9 and t_ < a_


def test_cantilever_partial_udl_solver():
    """連續梁部分均布解：全長恆等、切段疊加、極短段收斂到集中載重影響線。"""
    from bridgecalc.influence_cont import (cont_moment_partial_udl as pu, cont_dl_moment,
                                           cont_moment_il)
    spans, w = [40.0, 50.0, 40.0], 30.0
    tot = sum(spans)
    for i in range(27):
        x = tot * i / 26
        assert abs(pu(spans, [(0.0, tot, w)], x) - cont_dl_moment(spans, w, x)) < 1e-7 * max(1.0, tot)
        a = pu(spans, [(10.0, 30.0, w)], x)
        b = pu(spans, [(10.0, 22.0, w)], x) + pu(spans, [(22.0, 30.0, w)], x)
        assert abs(a - b) < 1e-7 * max(1.0, abs(a))
    # dl→0 時部分均布 → 集中載重（二階收斂：dl 縮 10 倍，誤差縮 ~100 倍）
    errs = []
    for dl in (1.0, 0.1):
        errs.append(abs(pu(spans, [(70.0 - dl / 2, 70.0 + dl / 2, w)], 55.0)
                        - cont_moment_il(spans, 55.0, 70.0) * w * dl))
    assert errs[1] < errs[0] / 50


def test_cantilever_X1X0_C2():
    """懸臂工法 X₁／X₀ 自動組成：閉合解、疊加原理、與 H3 既有算路交叉驗證。"""
    from bridgecalc import (cantilever_units, cantilever_M_I, cantilever_M_I_points,
                            cantilever_unbalanced, cantilever_falsework, cantilever_covered,
                            cantilever_X1X0, cantilever_schedule, cantilever_stages,
                            multi_stage_redistribution, cantilever_moment)
    from bridgecalc.influence_cont import cont_moment_partial_udl as pu, cont_dl_moment
    spans, w = [80.0, 80.0], 110.3
    u = cantilever_units(spans, [80.0], [40.0, 120.0])
    assert [(x.a_left, x.a_right) for x in u] == [(40.0, 40.0)]
    # 自動佈置：墩間跨合龍於跨中、端跨合龍距墩 end_frac×跨長、其餘為支架段
    from bridgecalc import cantilever_layout
    assert cantilever_layout(spans) == ([80.0], [40.0, 120.0])
    assert cantilever_layout([40.0, 50.0, 40.0]) == ([40.0, 90.0], [20.0, 65.0, 110.0])
    sp4 = [60.0, 100.0, 100.0, 60.0]
    assert [(v.a_left, v.a_right) for v in cantilever_units(sp4, *cantilever_layout(sp4))] == \
        [(30.0, 50.0), (50.0, 50.0), (50.0, 30.0)]
    assert cantilever_covered(u) == [(40.0, 120.0)]
    assert cantilever_falsework(spans, u) == [(0.0, 40.0), (120.0, 160.0)]
    # 閉合解：墩頂 −w·a²/2、臂端 0、臂上任一點 −w(tip−x)²/2
    assert abs(cantilever_M_I(u, w, 80.0) - (-w * 40 ** 2 / 2)) < 1e-9
    assert abs(cantilever_M_I(u, w, 120.0)) < 1e-9 and abs(cantilever_M_I(u, w, 40.0)) < 1e-9
    assert abs(cantilever_M_I(u, w, 100.0) - (-w * 20 ** 2 / 2)) < 1e-9
    assert abs(cantilever_M_I(u, w, 20.0)) < 1e-9        # 支架段：自重尚未上結構
    # 兩臂等長 → 不平衡彎矩 0；不等臂 → w(a_R²−a_L²)/2
    assert abs(cantilever_unbalanced(u, w)[0][1]) < 1e-9
    u2 = cantilever_units(spans, [80.0], [30.0, 120.0])
    assert abs(cantilever_unbalanced(u2, w)[0][1] - w * (40 ** 2 - 50 ** 2) / 2) < 1e-6
    # 疊加原理：懸臂段 + 支架段 = 全長連續
    for x in (0.0, 20.0, 40.0, 60.0, 80.0, 120.0, 150.0):
        both = pu(spans, [(40.0, 120.0, w)], x) + pu(spans, [(0.0, 40.0, w), (120.0, 160.0, w)], x)
        assert abs(both - cont_dl_moment(spans, w, x)) < 1e-6
    r = cantilever_X1X0(spans, u, w, dphi=1.0, w_sdl=15.0)
    assert r.linear_ok and abs(r.lam - 1 / 1.8) < 1e-9
    assert abs(r.piers[0][1] - (-w * 40 ** 2 / 2)) < 1e-6      # X₁
    assert abs(r.closures[0][1]) < 1e-9                        # 合龍點 X₁ = 0（自由端）
    assert r.closures[0][2] > 0 and r.closures[0][3] > 0       # 潛變生成正束制彎矩
    # X₁ < X_final < X₀（重分配朝一次完工值漂移，但到不了）
    assert r.piers[0][1] < r.piers[0][3] < r.piers[0][2]
    # 🔴 誤用閉合解：把合龍後載重塞進 X₀ → 誤差恰 (λ−1)·M_post
    ip = min(range(len(r.xs)), key=lambda k: abs(r.xs[k] - 80.0))
    assert abs(r.lumped_err_pier - (r.lam - 1.0) * r.M_post[ip]) < 1e-6
    assert r.lumped_err_pier > 0 and r.M_dead_total[ip] < 0     # 少算負彎矩＝偏不安全
    # λ→0 退化：無重分配
    r0 = cantilever_X1X0(spans, u, w, dphi=0.0)
    assert all(abs(a - b) < 1e-9 for a, b in zip(r0.M_I, r0.M_inf))
    # 🔴 與既有 H3 算路交叉驗證：逐節塊集中載重 + 掛籃（尖端外）→ 90,861.25
    tbl = [("0號塊", 2.0, 605.0), ("S1", 6.75, 643.0), ("S2", 11.25, 599.0),
           ("S3", 15.75, 550.0), ("S4", 20.25, 497.0), ("S5", 24.75, 439.0),
           ("S6", 29.25, 385.0), ("S7", 33.75, 353.0), ("S8", 38.25, 341.0)]
    lo = [(80.0 + d, g) for _, d, g in tbl]
    m_h3 = cantilever_moment([g for _, _, g in tbl[1:]], [80.0 + d - 84.0 for _, d, _ in tbl[1:]],
                             800.0, 36.5)
    assert abs(cantilever_M_I_points(u, lo + [(120.5, 800.0)], 84.0, "R", 1.0) + m_h3) < 1e-9
    # overhang 未給時掛籃落在臂端外會被丟掉（回歸保護）
    assert abs(cantilever_M_I_points(u, lo + [(120.5, 800.0)], 84.0, "R")
               - cantilever_M_I_points(u, lo, 84.0, "R")) < 1e-9
    # 逐節塊多階段：越晚澆的節塊合龍時材齡越小 → λ 越大
    segs, sch = [], []
    for (nm, d, g), ts in zip(tbl, cantilever_schedule(9, 10.0, 7.0, 30.0)):
        segs += [(nm + "R", 80.0 + d, g), (nm + "L", 80.0 - d, g)]
        sch += [ts, ts]
    ms = multi_stage_redistribution(cantilever_stages(spans, u, segs, 80.0, sch))
    lams = [row[1] for row in ms.rows[::2]]
    assert all(a < b for a, b in zip(lams, lams[1:]))
    # 束制場自平衡 → ΔM 支承間線性（逐節塊版；集中載重亦成立）
    dM = lambda xx: sum(sp.M_II - sp.M_I for sp in cantilever_stages(spans, u, segs, xx, sch))
    d0, d80 = dM(0.0), dM(80.0)
    assert abs(d0) < 1e-9
    assert all(abs(dM(xx) - d80 * xx / 80.0) < 1e-6 for xx in (10.0, 20.0, 40.0, 60.0, 70.0))
    # 🔴 變深度箱梁：等效均布高估懸臂彎矩（自重集中在墩附近、力臂短）
    over = cantilever_M_I(u, w, 80.0) / ms.M_I_total
    assert 1.10 < over < 1.15


if __name__ == "__main__":
    L = compute_losses(ten, sec, M_DC, M_DW)
    c = combinations(M_DC, M_DW, M_LL_IM)
    st, sb = stresses(L.Pe, sec, ten.e, c["Service_I"])
    pem = Pe_min_zero_tension(sec, ten.e, c["Service_I"])
    print("=== 40m 參考橋黃金答案重現（台灣 HS20-44、8組×19股最小設計）===")
    print(f"  M_LL+IM(2車道) = {M_LL_IM:7.0f} kN·m   [golden 6,837]")
    print(f"  f_cgp          = {L.fcgp:7.2f} MPa    [8.60]")
    print(f"  總損失         = {L.loss_pct*100:7.1f} %      [20.1]")
    print(f"  fpe            = {L.fpe:7.0f} MPa    [1,115]")
    print(f"  Pe             = {L.Pe/1e3:7.0f} kN     [23,720]")
    print(f"  Strength TW    = {c['Strength_TW']:7.0f} kN·m   [52,283]")
    print(f"  Service I      = {c['Service_I']:7.0f} kN·m   [35,637]")
    print(f"  sigma_bot      = {sb:+7.2f} MPa    [-0.91]")
    print(f"  sigma_top      = {st:+7.2f} MPa    [-6.87]")
    print(f"  Pe_min(零拉)   = {pem/1e3:7.0f} kN     [22,311]")
    print(f"  設計足夠       = {'OK' if L.Pe>=pem else 'NG'}  (Pe {L.Pe/1e3:.0f} >= Pe_min {pem/1e3:.0f})")
    s = _shear_D1()
    print("\n=== D1 腹板抗剪（109.01 §8.20，h/2 斷面，每腹板；[ ] 為獨立重算值）===")
    print(f"  Vu={s.Vu/1e3:.0f}[2,536]  fpc={s.fpc:.2f}[4.68]  Vp={s.Vp/1e3:.0f}[1,246]")
    print(f"  Vcw={s.Vcw/1e3:.0f}[2,610]  Vci={s.Vci/1e3:.0f}[7,643] → {s.governs} 控制  Vs_req={s.Vs_req/1e3:.0f}[207]")
    print(f"  phiVn(D16@250)={phiVn(s.Vc, 397.4/250, s.d)/1e3:.0f}[3,358]  sigma1={s.sigma1:.2f}（AASHTO，參考，限 {s.sigma1_limit:.2f}）")

    ten19 = Tendon(8, 19, 1109)
    L19 = compute_losses(ten19, sec, M_DC, M_DW)
    _, sb19 = stresses(L19.Pe, sec, ten19.e, c["Service_I"])
    print("\n=== ★ 改回 8組×19股 → 引擎自動證明需增配 ===")
    print(f"  損失={L19.loss_pct*100:.1f}%  Pe={L19.Pe/1e3:.0f}kN  sigma_bot={sb19:+.2f} MPa (>0=底緣拉→台灣零拉失敗)")
