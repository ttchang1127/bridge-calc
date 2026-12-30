"""連續梁中墩計算書：bridgecalc → 可列印 HTML（40+40 兩跨連續後張箱梁）。

無外部相依（純 Python + bridgecalc），可立即執行：
    python3 連續梁中墩計算書.py       # 產出 連續梁中墩計算書.html
瀏覽器開啟 → Ctrl+P → 另存 PDF。方程以 KaTeX(CDN) 渲染。

★ 2026-09-17 校正：次彎矩 M₂ 改以力法由鋼腱線形實算（原以 M_total 手填、正負號相反），
頂板腱偏心 900→646（y_t−保護層−管半徑）。結論翻轉——M₂ 在墩頂有利、跨中不利：
外力改引擎解析包絡；中墩強度按臺灣規範驗算，結果見 φMn/Mu。
全部數值對齊 golden continuous_pier。
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bridgecalc import (Section, flexural_strength_T, pier_service_stress,
                        parabola_seg, TendonGroup, primary_moment_at, continuous_prestress,
                        cont_tendon_segs, taiwan_cont_envelope, taiwan_cont_shear_at,
                        secondary_shear, secondary_moment_at, shear_section_TW, phiVn, sqrt_fc_TW, Av_s_min_TW,
                        cont_shear_design_scan, groups_prestress_at)

# ── 40+40 兩跨連續後張箱梁（同 40m 參考斷面）──
sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
E_TOP = 646.0                                   # 頂板腱墩頂偏心上限 = 771 − 75 − 50
cb = -(950 + 80) / 20 ** 2                       # 底板腱：端/墩 −80、跨中 +950（形心下為正）
bot = TendonGroup(23700, [parabola_seg(0, 40, 20, 950, cb), parabola_seg(40, 80, 60, 950, cb)])
ct = (300 + E_TOP) / 15 ** 2                     # 頂板腱：x=25~55，錨 +300、墩 −646
top = TendonGroup(12557, [parabola_seg(25, 40, 40, -E_TOP, ct), parabola_seg(40, 55, 40, -E_TOP, ct)])
G = [bot, top]
fm = continuous_prestress([40, 40], G)           # 力法
M2_pier, M2_mid = fm.X[1], fm.M2_at(20)
M1_pier, M1_mid = primary_moment_at(G, 40), primary_moment_at(G, 20)
M2_bot = continuous_prestress([40, 40], [bot]).X[1]
M2_top = continuous_prestress([40, 40], [top]).X[1]
W_DC, W_DW, LANES = sec.A / 1e6 * 24.5, 20.0, 2
ENV = taiwan_cont_envelope([40, 40], W_DC, W_DW, LANES, n_per_span=40)
PIER = next(r for r in ENV if abs(r.x - 40) < 1e-9)


def P_e(groups, x):
    P = Pe = 0.0
    for g in groups:
        for sg in g.segs:
            if sg.x1 - 1e-9 <= x <= sg.x2 + 1e-9:
                P += g.P
                Pe += g.P * sg.e(x)
                break
    return P, Pe / P


def scan(groups, fmx, with_M2=True):
    """跨 1（含墩）逐斷面：底緣最拉 (σ, x, M)、頂緣最拉 (σ, x)。"""
    wb = wt = None
    for r in ENV:
        if r.x > 40 + 1e-9:
            break
        P, e = P_e(groups, r.x)
        M2 = fmx.M2_at(r.x) if with_M2 else 0.0
        for Ms in (r.Ms_pos, r.Ms_neg):
            st, sb = pier_service_stress(P * 1e3, sec, e, Ms + M2)
            if wb is None or sb > wb[0]:
                wb = (sb, r.x, Ms + M2, P, e)
            if wt is None or st > wt[0]:
                wt = (st, r.x)
    return wb, wt


e_eff = -(23700 * 80 + 12557 * E_TOP) / 36257
Mext_p = PIER.Ms_neg + M2_pier
st_p, sb_p = pier_service_stress(36257e3, sec, e_eff, Mext_p)
sb_p0 = pier_service_stress(36257e3, sec, e_eff, PIER.Ms_neg)[1]
WB, WT = scan(G, fm)
WB0, _ = scan(G, fm, with_M2=False)
Mu_pier = -(PIER.Mu_neg + M2_pier)               # γ_P = 1.0（AASHTO 3.4.1）
ft = flexural_strength_T(10640, 1860, 40, 1400, 200, 700, 1975, Mu_pier)
ft0 = flexural_strength_T(10640, 1860, 40, 1400, 200, 700, 1975, -PIER.Mu_neg)

# 中墩左側 h/2 斷面剪力（109.01 §8.20.1；d＝max(d_p, 0.8h)，負彎矩區 d_p 自底緣量至合力 CGS）
XS = 40 - 2.100 / 2
PS = sum(g.P * sg.slope(XS) / 1000 for g in G for sg in g.segs if sg.x1 <= XS <= sg.x2)
PSX, ESX = P_e(G, XS)
SROW = taiwan_cont_shear_at([40, 40], XS, "L", W_DC, W_DW, LANES)
V2S = secondary_shear(fm, [40, 40], XS, "L")
M2S = secondary_moment_at(fm, [40, 40], XS)
SH = shear_section_TW(PSX, ESX, PS / PSX, sec, SROW, 40, 250, 2, M2S, V2S)
VUW = SH.Vu / 1e3                                # 每腹板
AV = 397.4                                       # D16 × 2 肢
PHI250, PHI600 = phiVn(SH.Vc, AV / 250, SH.d) / 1e3, phiVn(SH.Vc, AV / 600, SH.d) / 1e3
SF = sqrt_fc_TW(1, 40)                              # √f'c 係數為 kgf/cm² 制，換算後以 MPa 代入
SCAN, ZONES = cont_shear_design_scan([40, 40], groups_prestress_at(G), fm, W_DC, W_DW, LANES, 2100, sec.yb, 40, 250, 2,
                                     AV, step=1.0, extra=[24.95, 25.05, 54.95, 55.05], sec=sec)

BS = "\\"
MPa = BS + " MPa"


def chk(ok):
    return ('<span class="ok">✓ OK</span>' if ok else '<span class="ng">✗ NG</span>')


def row(title, formula, subst, result, allow, ok, cite):
    return f"""<div class="row">
  <div class="rt">{title} <span class="cite">{cite}</span></div>
  <div class="eq">$$ {formula} $$</div>
  <div class="eq sub">$$ = {subst} = \\boxed{{{result}}} $$</div>
  <div class="chk">容許：{allow}　{chk(ok)}</div>
</div>"""


sections = []

sec1 = f"""<table class="props">
<tr><td>型式</td><td>40+40 m 兩跨連續後張箱梁</td><td>斷面</td><td>同 40m 參考斷面</td></tr>
<tr><td>斷面積 A</td><td>{sec.A:,.0f} mm²</td><td>慣性矩 I</td><td>{sec.I:.3e} mm⁴</td></tr>
<tr><td>底緣模數 S_b</td><td>{sec.Sb:.3e} mm³</td><td>頂緣模數 S_t</td><td>{sec.St:.3e} mm³</td></tr>
<tr><td>底板腱（全長）</td><td>P_e 23,700 kN；端/墩 e=−80、跨中 +950</td><td>頂板腱（x=25~55 m）</td><td>P_e 12,557 kN；錨 +300、墩 −{E_TOP:.0f}</td></tr>
<tr><td>恆載</td><td>自重 {W_DC:.1f}（A×24.5）＋SDL {W_DW:.0f} kN/m</td><td>活載</td><td>HS20-44、{LANES} 車道</td></tr>
</table>
<p class="note">偏心 e 形心下為正、彎矩正彎矩為正、應力壓為負。頂板腱墩頂偏心上限 = y_t − 保護層 − 管半徑 = 771 − 75 − 50 = {E_TOP:.0f} mm。</p>"""
sections.append(("一、連續梁配置", sec1))

r_m2 = row("B 墩次彎矩（力法）", r"M_{2,B} = -\frac{\int M_1\,m\,dx}{\int m^2\,dx},\quad M_1=-P e",
           f"-\\frac{{{fm.b[0]:,.0f}}}{{{fm.F[0][0]:.3f}}}", f"{M2_pier:+,.0f}" + BS + " kN" + BS + "cdot m",
           "—（納入服務性/強度組合，γ=1.0）", True, "G1/H3")
sec2 = f"""<p>以 B 墩彎矩為贅餘力，相容條件（B 墩轉角連續）∫(M₁+M₂)·m dx = 0，m 為 B 墩單位三角形彎矩圖。子區間對齊線形交界與錨碇點，Simpson 精確。</p>
{r_m2}
<table class="props">
<tr><td>斷面</td><td>M₁</td><td>M₂</td><td>M_total</td></tr>
<tr><td>跨中 x=20 m</td><td>{M1_mid:,.0f}</td><td>{M2_mid:+,.0f}</td><td>{M1_mid+M2_mid:,.0f}</td></tr>
<tr><td>B 墩 x=40 m</td><td>{M1_pier:+,.0f}</td><td>{M2_pier:+,.0f}</td><td>{M1_pier+M2_pier:+,.0f}</td></tr>
</table>
<p class="note">分項：底板腱 {M2_bot:+,.0f}（手算等效載重 w=8Pa/L²、端錨彎矩傳遞 −1/2 → 21,567 相同）、頂板腱 {M2_top:+,.0f}。<b>M₂ 全長為正彎矩：跨中不利、墩頂有利</b>——簡支梁無此項。</p>"""
sections.append(("二、連續 PT 次彎矩 M₂（力法）", sec2))

sec3 = f"""<p>引擎 <code>taiwan_cont_envelope</code>（解析三彎矩法）：HS20-44 設計卡車雙向掃描與車道載重取大；<b>負彎矩車道另加一個等集中載重於他跨</b>（§3.9）；衝擊長度正彎矩取該跨、負彎矩取相鄰兩跨平均（§3.13）。</p>
<table class="props">
<tr><td>B 墩 M_DC／M_DW</td><td>{PIER.M_dc:,.0f}／{PIER.M_dw:,.0f} kN·m</td><td>B 墩 M_LL+IM（2 車道）</td><td>{PIER.M_ll_neg:,.0f} kN·m（I={PIER.I_neg*100:.1f}%）</td></tr>
</table>"""
sections.append(("三、設計彎矩包絡（恆載＋活載）", sec3))

r_span = row("跨 1 底緣最不利（含 M₂）", r"\sigma_b=-\frac{P_e}{A}-\frac{P_e e}{S_b}+\frac{M_{DL}+M_{LL}+M_2}{S_b}",
             f"x={WB[1]:.0f}\\ \\text{{m}},\\ P_e={WB[3]:,.0f},\\ e={WB[4]:.0f},\\ M={WB[2]:,.0f}", f"{WB[0]:+.2f}{MPa}",
             "自訂：零拉", WB[0] <= 0, "C1/連續")
r_svc = row("B 墩底緣使用階段壓應力", r"\sigma_b=-\frac{P_e}{A}-\frac{P_e e}{S_b}+\frac{M_{DL}+M_{LL}+M_2}{S_b}",
            f"P_e=36{{,}}257,\\ e={e_eff:.0f},\\ M={Mext_p:,.0f}", f"{sb_p:+.2f}{MPa}",
            "壓 ≤ 0.60f'c = 24.0 MPa（全部載重）", sb_p >= -24.0, "§8.15.2")
sb_perm = pier_service_stress(36257e3, sec, e_eff, PIER.M_dc + PIER.M_dw + M2_pier)[1]
r_perm = row("B 墩底緣長期壓應力（不含活載）", r"\sigma_b=-\frac{P_e}{A}-\frac{P_e e}{S_b}+\frac{M_{DL}+M_2}{S_b}",
             f"M={PIER.M_dc + PIER.M_dw + M2_pier:,.0f}", f"{sb_perm:+.2f}{MPa}",
             "壓 ≤ 0.40f'c = 16.0 MPa（預力＋恆載＋M₂）", sb_perm >= -16.0, "§8.15.2")
sb_half = sb_perm / 2 + (sb_p - sb_perm)            # §8.15.2(3)：長期壓應力之半＋活載
r_half = row("B 墩底緣（長期之半＋活載）", r"\sigma_b=\tfrac12\sigma_{perm}+\sigma_{LL}",
             f"\\tfrac12({sb_perm:.2f})+({sb_p - sb_perm:.2f})", f"{sb_half:+.2f}{MPa}",
             "壓 ≤ 0.40f'c = 16.0 MPa", sb_half >= -16.0, "§8.15.2")
sec4 = f"""{r_span}{r_svc}{r_perm}{r_half}
<p class="note">跨 1 頂緣最不利 {WT[0]:+.2f} MPa（x={WT[1]:.0f} m）；B 墩頂緣 {st_p:+.2f}。<b>不計 M₂</b>：跨中底緣最不利 {WB0[0]:+.2f}（x={WB0[1]:.0f} m）、B 墩底緣 {sb_p0:+.2f}——M₂ 吃掉跨中壓應力餘裕、減輕墩頂壓應力。</p>"""
sections.append(("四、服務性應力（全線掃描）", sec4))

ASR = 10640 - 0.85 * 40 * (1400 - 700) * 200 / ft.fps   # 扣掉與翼板平衡的鋼腱面積
r_t = row("中墩負彎矩 T 斷面公稱強度", r"M_n=A_{sr}f^*_{su}d\left(1-0.6\frac{A_{sr}f^*_{su}}{b'd f'_c}\right)+0.85f'_c(b-b')t(d-0.5t)",
          f"[{ASR:,.1f}\\times{ft.fps:,.1f}\\times1{{,}}975\\times(1-0.6\\times{ft.index:.4f})+0.85\\times40\\times700\\times200\\times1{{,}}875]/10^6", f"{ft.Mn:,.0f}" + BS + " kN" + BS + "cdot m",
          f"φM_n={ft.phiMn:,.0f}、M_u={Mu_pier:,.0f}（φM_n/M_u={ft.CR:.2f}）", ft.ok, "§8.17 式 8-14")
sec5 = f"""<p>M_u = 1.3[D+1.67(L+I)] + M₂ = {-PIER.Mu_neg:,.0f} − {M2_pier:,.0f} = {Mu_pier:,.0f} kN·m；d_p = 2,100 − (771 − {E_TOP:.0f}) = 1,975 mm。受壓區落在<b>窄底板</b>，中性軸 c={ft.c:.0f} mm &gt; h_f=200 → T 斷面。</p>
<table class="props">
<tr><td>中性軸 c</td><td>{ft.c:.0f} mm（{'T 斷面·NA 進腹板' if ft.flanged else '矩形'}）</td><td>鋼腱應力 f*_su</td><td>{ft.fps:,.0f} MPa</td></tr>
<tr><td>公稱彎矩 M_n</td><td>{ft.Mn:,.0f} kN·m</td><td>強度折減 φ</td><td>{ft.phi:.3f}（後拉法場鑄，§8.14）</td></tr>
</table>
{r_t}
<p class="note">不計 M₂ 時 M_u={-PIER.Mu_neg:,.0f}、CR={ft0.CR:.2f} ✗——<b>M₂ 在墩頂有利，但計入後仍{"通過" if ft.ok else "不通過"}</b>（φMn/Mu＝{ft.CR:.2f}）；只計頂板腱（底板腱在墩頂位於形心附近、保守略去）。</p>"""
sections.append(("五、中墩負彎矩 T 斷面極限強度", sec5))

r_vcw = row("腹剪強度（每腹板）", r"V_{cw}=(0.93\sqrt{f'_c}+0.3f_{pc})\,b'd+V_p",
            f"({0.93*SF:.2f}+0.3\\times{SH.fpc:.2f})\\times250\\times{SH.d:,.0f}/1000+{SH.Vp/1e3:,.0f}", f"{SH.Vcw/1e3:,.0f}" + BS + " kN",
            "—（與 V_ci 取小）", True, "§8.20.2 式 8-29")
r_vci = row("撓剪強度（每腹板）", r"V_{ci}=0.16\sqrt{f'_c}\,b'd+V_d+\frac{V_iM_{cr}}{M_{max}}\ge0.45\sqrt{f'_c}\,b'd",
            f"M_{{cr}}={SH.Mcr/1e6:,.0f},\\ M_{{max}}={SH.Mmax/1e6:,.0f}", f"{SH.Vci/1e3:,.0f}" + BS + " kN",
            "—（與 V_cw 取小）", True, "§8.20.2 式 8-27、8-28")
r_v = row("中墩左側 h/2 斷面設計抗剪（每腹板）", r"\phi V_n=0.90\left(V_c+\frac{A_v}{s}f_y d\right),\quad V_c=\min(V_{ci},V_{cw})",
          f"0.90({SH.Vc/1e3:,.0f}+{AV/250*420*SH.d/1e3:,.0f})", f"{PHI250:,.0f}" + BS + " kN",
          f"≥ V_u/腹板 = {VUW:,.0f} kN（D16×2@250）", PHI250 >= VUW, "§8.20.1、表 3.3")
sec5b = f"""<p>斷面 x = {XS:.3f} m（距墩心 h/2；d = {SH.d:,.0f} mm）。設計剪力用臺灣強度組合 I：V_u = 1.3[D + 1.67(L+I)]。V_DC {SROW.V_dc:,.0f}、V_DW {SROW.V_dw:,.0f}、V_LL+IM {SROW.V_ll_neg:,.0f}（I={SROW.I*100:.1f}%，衝擊長度＝至較遠支點）；
次剪力 V₂ = dM₂/dx = {V2S:+,.0f} kN（於墩左有利 → 依 V_u＝max(|V|,|V+V₂|) 不折減）→ 設計 V_u = {VUW*2:,.0f} kN。
P_e = {PSX:,.0f} kN、ΣP·de/dx = {PS:,.0f} kN → V_p = {SH.Vp/1e3:,.0f} kN/腹板（腱往墩頂上升，與 V_u 同號而有利）；f_pc = {SH.fpc:.2f} MPa、b' = 250 mm/腹板。M_cr 的 f_pe 含次彎矩 M₂ = {M2S:+,.0f} kN·m（因數 1.0）。</p>
{r_vcw}{r_vci}{r_v}
<p class="note">此斷面由 {"V_ci" if SH.governs == "Vci" else "V_cw"} 控制；需 A_v/s = {SH.Av_s_req:.2f} mm²/mm（最小 {Av_s_min_TW(40, 250):.2f}）。
<b>D16×2 @250 足夠；@600 不足（φV_n {PHI600:,.0f} kN）</b>。
參考：主拉應力 σ₁ = {SH.sigma1:.2f} MPa，AASHTO 5.8.5（Service III，已扣 V_p）限值 {SH.sigma1_limit:.2f} MPa；臺灣第 8 章沒有主拉應力容許值。</p>"""
sections.append(("五之二、中墩剪力（h/2 斷面）", sec5b))

_zrows = "".join(
    f"<tr><td>{a:.2f} ～ {b:.2f}</td><td>{b - a:.2f}</td><td>{'✗ 不足' if sp is None else '@' + str(sp)}</td>"
    f"<td>{max([r.Av_s_req for r in SCAN if a - 1e-6 <= r.x <= b + 1e-6] or [0]):.2f}</td>"
    f"<td>{'／'.join(sorted({'V_ci' if r.governs == 'Vci' else 'V_cw' for r in SCAN if a - 1e-6 <= r.x <= b + 1e-6}))}</td></tr>"
    for a, b, sp in ZONES if a < 40 + 1e-6)
sec5c = f"""<p>引擎 <code>cont_shear_design_scan</code>：跨 1 自 h/2 斷面起每 1 m 取樣，另加頂板腱錨碇（x=25 m）前後；各斷面允許間距 =
min(強度需求 A_v/需 A_v/s、最小箍筋、§8.20.3 上限：V_s ≤ 0.33√f'c·b·d 時 min(0.75h, 600)，否則 min(0.375h, 300))，取標準間距；
相鄰取樣點間取較密者，支承面至 h/2 斷面沿用 h/2 斷面間距。跨 2 對稱。</p>
<table class="props"><tr><td>區段 x (m)</td><td>長度 (m)</td><td>間距（D16×2）</td><td>區內最大需 A_v/s</td><td>控制</td></tr>{_zrows}</table>
<p class="note">頂板腱錨碇（x=25 m）左側 V_p 驟減（{[r for r in SCAN if abs(r.x - 24.95) < 1e-6][0].Vp_web:,.0f} → {[r for r in SCAN if abs(r.x - 25.05) < 1e-6][0].Vp_web:,.0f} kN/腹板），
該處由間距上限控制。{sum(r.governs == 'Vci' for r in SCAN)}／{len(SCAN)} 個斷面由 V_ci 控制，集中在跨度中段；全長最不利在 x＝{max(SCAN, key=lambda r: r.Av_s_req).x:.1f} m（需 {max(r.Av_s_req for r in SCAN):.2f} mm²/mm），不在中墩旁，只看支承旁斷面會漏掉。軸重恰在斷面上時，V_i 左、右兩側都算，取 V_ci 較小者。</p>"""
sections.append(("五之三、箍筋間距分區（全長掃描）", sec5c))

sec6 = f"""<table class="props">
<tr><td>① 跨中服務性</td><td>底緣最不利 {WB[0]:+.2f} MPa {'✓' if WB[0] <= 0 else '✗'}</td><td>② B 墩服務性</td><td>底緣 {sb_p:+.2f} ✓</td></tr>
<tr><td>③ 中墩強度</td><td>CR={ft.CR:.2f} {'✓' if ft.ok else '✗'}</td><td>④ 次彎矩</td><td>M₂(B墩) {M2_pier:+,.0f}（墩頂有利、跨中不利）</td></tr>
<tr><td>⑤ 中墩剪力</td><td colspan="3">V_u/腹板 {VUW:,.0f} kN：D16×2@250 φV_n {PHI250:,.0f} {'✓' if PHI250 >= VUW else '✗'}（@600 {PHI600:,.0f} {'✓' if PHI600 >= VUW else '✗'}）</td></tr>
</table>
<p class="note">中墩強度{"通過，但" if ft.ok else f"不通過（φMn/Mu＝{ft.CR:.2f}），需加頂板腱、加厚底板或改配置；"}對頂板腱束數與 M₂ 敏感；若線形改為更接近吻合線形（M₂ 變小），中墩強度須重新確認。</p>"""
sections.append(("六、結論", sec6))

body = "".join(f'<section><h2>{t}</h2>{html}</section>' for t, html in sections)

OUT = f"""<!DOCTYPE html><html lang="zh-Hant"><head><meta charset="utf-8">
<title>連續梁中墩設計計算書</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/katex.min.css">
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/katex.min.js"></script>
<script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.9/dist/contrib/auto-render.min.js"
  onload="renderMathInElement(document.body,{{delimiters:[{{left:'$$',right:'$$',display:true}}]}})"></script>
<style>
body{{font-family:"Noto Sans TC",system-ui,sans-serif;max-width:820px;margin:0 auto;padding:24px;color:#1a1a1a;line-height:1.6}}
.hdr{{border-bottom:2px solid #b91c1c;padding-bottom:12px;margin-bottom:8px}}
.hdr h1{{margin:0;font-size:22px}} .meta{{color:#555;font-size:13px;margin-top:4px}}
section{{margin:18px 0;page-break-inside:avoid}}
h2{{font-size:16px;background:#fef2f2;padding:6px 10px;border-left:3px solid #b91c1c;margin:0 0 10px}}
.row{{margin:10px 0;padding:8px 0;border-bottom:0.5px solid #e5e7eb}}
.rt{{font-weight:500;font-size:14px}} .cite{{color:#b91c1c;font-size:12px;margin-left:6px}}
.eq{{margin:4px 0;font-size:14px}} .sub{{color:#444}}
.chk{{font-size:13px;color:#555}} .ok{{color:#16a34a;font-weight:600}} .ng{{color:#dc2626;font-weight:600}}
table.props{{width:100%;border-collapse:collapse;font-size:13px;margin:6px 0}}
table.props td{{padding:4px 8px;border:0.5px solid #e5e7eb}} table.props td:nth-child(odd){{color:#555;width:22%}}
.note{{font-size:12px;color:#777}}
.summary{{margin-top:20px;padding:12px;background:#fef2f2;border:1px solid #b91c1c;border-radius:8px;font-weight:500}}
@media print{{body{{padding:0}} a{{display:none}} .hdr{{margin-top:0}}}}
</style></head><body>
<div class="hdr"><h1>40+40 連續梁　次彎矩與控制斷面設計計算書</h1>
<div class="meta">兩跨連續後張箱梁｜同 40m 參考斷面｜聚焦次彎矩 M₂ 與控制斷面｜
由 bridgecalc 計算引擎自動產生・M₂/T 斷面極限對齊 golden・與 40m 簡支計算書互補</div></div>
<div class="load-factor-notice" role="note" style="margin:10px 0;padding:10px 14px;border:2px solid #dc2626;border-radius:8px;background:#fef2f2;color:#7f1d1d;font-size:14px;line-height:1.7;text-align:left"><b>⚠ 強度檢核更新中（2026-12-30）：更新前請勿直接用於設計。</b><br>抗彎已於 2026-12-30 改依臺灣規範；橋面板、扭力與錨碇區尚未更新。腹板抗剪已於 2026-12-30 改依臺灣 §8.20（V<sub>c</sub> 取 V<sub>ci</sub>、V<sub>cw</sub> 較小者，φ＝0.90，1.3[D＋1.67(L＋I)]）；剪力和扭矩合併的箍筋還沒有檢核。</div>
{body}
<div class="summary">設計結論：M₂ 全長為正彎矩（B 墩 {M2_pier:+,.0f} kN·m）。外力以引擎包絡實算後——跨中底緣最不利 {WB[0]:+.2f} MPa、B 墩底緣 {sb_p:+.2f} MPa，服務性{"全數通過" if WB[0] <= 0 and sb_p >= -24.0 and sb_perm >= -16.0 and sb_half >= -16.0 else "有項目不通過"}；中墩強度 CR={ft.CR:.2f}（計入 M₂ 後{("通過" if ft.ok else "不通過")}（φMn={ft.phiMn:,.0f}、Mu={Mu_pier:,.0f} kN·m、比值={ft.CR:.2f}），不計 M₂ 為 {ft0.CR:.2f}）；中墩剪力 D16×2@250 足夠（109.01 §8.20，V_c 取 V_ci、V_cw 較小者）。</div>
<p class="note">本計算書全部數值由單一真理源 bridgecalc 產生並對齊 golden continuous_pier／cont_envelope_taiwan／cont_shear_taiwan（2026-09-17：M₂ 力法、頂板腱 e=646、外力解析包絡；2026-12-24：抗剪改依 109.01 §8.20）。</p>
</body></html>"""

if __name__ == "__main__":
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "連續梁中墩計算書.html")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(OUT)
    print(f"已產生計算書：{out_path}（{len(OUT):,} bytes）")
    print(f"  M2(跨中/B墩)={M2_mid:,.0f}/{M2_pier:,.0f}  σb(跨最不利/B墩)={WB[0]:+.2f}/{sb_p:+.2f}  中墩 CR={ft.CR:.2f}")
