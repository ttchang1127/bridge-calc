"""腹板抗剪（D1）：V_ci、V_cw、V_p、所需箍筋，另附 AASHTO 主拉應力參考檢核。

依據：公路橋梁設計規範 109.01 §8.20（p.165–167）、§8.14（φ＝0.90）、表 3.3（強度組合 I）。
    V_u ≤ φ(V_c + V_s)                                   (8-26)
    V_c ＝ min(V_ci, V_cw)                               §8.20.2 1.
    V_ci ＝ 0.16√f'c·b'd + V_d + V_i·M_cr/M_max ≥ 0.45√f'c·b'd   (8-27)
    M_cr ＝ (I/Y_t)(1.6√f'c + f_pe − f_d)                (8-28)
    V_cw ＝ (0.93√f'c + 0.3f_pc)b'd + V_p                (8-29)
    d ≥ 0.8h；V_u ＝ 1.3[D + 1.67(L+I)]
係數為 kgf/cm² 制，由程式換算成 MPa。規範 p.166 的 V_cw MPa 式印 0.1291，與換算（0.291）不符，不採用。
單位：力 N、長度 mm、應力 MPa、彎矩 N·mm（shear_section_TW 的 row 為 kN、kN·m）。

🔴 2026-12-24 更正（TC0648 A）：①V_cw 係數 0.3→0.93；②補 V_ci；③φ 0.85→0.90；④需求改臺灣載重因數；
   ⑤臺灣第 8 章無主拉應力容許值，改列 AASHTO 5.8.5（Service III、扣 V_p）僅供參考。五項必須一起使用。
適用範圍：後拉法、常重混凝土。先拉法傳遞長度內、輕質混凝土不適用。未含扭矩。
"""
from dataclasses import dataclass
from math import sqrt, inf
from .model import Section
from . import allowables

KGCM2 = 0.0980665            # 1 kgf/cm² ＝ 0.0980665 MPa
PHI_V_TW = 0.90              # §8.14 剪力
G_TW, G_TW_LL = 1.3, 1.67    # 表 3.3 強度組合 I：1.3[β_D·D + 1.67(L+I)]，撓曲構材 β_D＝1.0
G_LL_S3 = 0.80               # AASHTO Service III 活載因數（主拉應力參考檢核）


def sqrt_fc_TW(coef: float, fc: float) -> float:
    """規範 kgf/cm² 制的 coef·√f'c 換算成 MPa（fc 為 MPa）。"""
    return coef * sqrt(fc / KGCM2) * KGCM2


def factored_TW(dl: float, ll: float) -> float:
    """臺灣強度組合 I：1.3[D + 1.67(L+I)]（帶號；ll 已含衝擊、車道數與折減）。只用於抗剪。"""
    return G_TW * (dl + G_TW_LL * ll)


def effective_depth_TW(dp: float, h: float) -> float:
    """抗剪有效深度 d ≥ 0.8h（§8.20.2）。"""
    return max(dp, 0.8 * h)


def Vcw_TW(fc: float, fpc: float, bw: float, d: float, Vp: float) -> float:
    """式 (8-29)。V_p 有利為正、不利為負。"""
    return (sqrt_fc_TW(0.93, fc) + 0.3 * fpc) * bw * d + Vp


def Mcr_TW(fc: float, fpe: float, fd: float, I: float, yt: float) -> float:
    """式 (8-28)。f_pe：有效預力（含次彎矩 M2）在受拉緣的壓應力；f_d：不乘因數靜載在同緣的拉應力。"""
    return I / yt * (sqrt_fc_TW(1.6, fc) + fpe - fd)


def Vci_TW(fc: float, bw: float, d: float, Vd: float, Vi: float, Mmax: float, Mcr: float) -> float:
    """式 (8-27)。V_d、V_i 為順著設計剪力方向的分量；M_max≈0 時不會撓曲開裂，回傳 inf（不控制）。"""
    if Mmax <= 1e-6 * max(abs(Mcr), 1.0):
        return inf
    return max(sqrt_fc_TW(0.16, fc) * bw * d + Vd + Vi * Mcr / Mmax, sqrt_fc_TW(0.45, fc) * bw * d)


def principal_tension(fpc: float, tau: float) -> float:
    """形心處主拉應力 σ1 ＝ −f_pc/2 + √((f_pc/2)² + τ²)。"""
    return -fpc / 2 + sqrt((fpc / 2) ** 2 + tau ** 2)


@dataclass
class ShearResult:
    """每腹板結果（全斷面力 ÷ 腹板數）。力 N、應力 MPa。"""
    x: float            # m
    direction: int      # 設計剪力方向 +1／−1（dM/dx 慣例）
    Vu: float           # 每腹板設計剪力絕對值
    d: float            # mm
    fpc: float
    slope: float
    Vp: float           # 有利為正
    Vcw: float
    Vci: float          # inf＝不控制
    Vci_side: int       # 控制 V_ci 的彎矩方向 +1（正彎矩）／−1／0（無）
    Mcr: float          # 該側開裂彎矩 N·mm（全斷面；無則 nan）
    Mmax: float         # 該側外加乘因數彎矩 N·mm（全斷面；無則 0）
    Vc: float
    governs: str        # "Vci"／"Vcw"
    Vs_req: float       # 可為負（混凝土已足夠）
    Av_s_req: float     # 強度需要的箍筋 mm²/mm（未含最小量）
    tau: float          # Service III、已扣 V_p（AASHTO，參考）
    sigma1: float
    sigma1_limit: float
    sigma1_ok: bool


def shear_section_TW(P: float, e: float, slope: float, section: Section, row, fc: float, bw: float,
                     n_webs: int = 2, M2: float = 0.0, V2: float = 0.0, fsy: float = 420.0,
                     phi: float = PHI_V_TW, yb_ref: float = None, states=None) -> ShearResult:
    """任意斷面腹板抗剪（每腹板）。

    P 全斷面有效預力 kN；e 鋼腱偏心 mm（參考軸、形心下為正）；slope＝de/dx（無因次）；section 局部斷面。
    row：taiwan_cont_shear_at 的列（V、M 及產生最大彎矩時的同時剪力）；M2、V2：預力次彎矩 kN·m、次剪力 kN。
    yb_ref：參考軸距底（變斷面時給參考斷面的 ȳb；預設同 section.yb）。
    states：[(V_dc, M_dc), ...] 恆載狀態（逐跨施工 t₁／∞）；預設只用 row 的值。

    · 兩個剪力方向都檢核；V2 因數 1.0，有利時不折減。V_p 與設計剪力反向時取負值。
    · V_ci 對正、負彎矩兩側分別計算（該側乘因數彎矩含 M2 後確實為該方向才適用），取小。
      M_max、V_i 由外加載重算：M_max＝1.3[D+1.67L]−D；V_i 用產生該最大彎矩的同一載重位置。
      軸重恰在斷面上時，斷面左、右兩側的同時剪力不同，兩側都算、取 V_ci 較小者。
    · 取需要箍筋最多者；都不需要時取 V_u 最大者。
    """
    yb0 = section.yb if yb_ref is None else yb_ref
    A, I, h, yb = section.A, section.I, section.h, section.yb
    e_loc = e - (yb0 - yb)                               # 對局部形心的偏心
    fpc = P * 1e3 / A
    yc = yb0 - e                                         # 鋼腱距底
    lim = allowables.principal_tension_AASHTO(fc)
    best = None
    for Vdc, Mdc in (states or [(row.V_dc, row.M_dc)]):
        D, VD = Mdc + row.M_dw, Vdc + row.V_dw
        neg = D + M2 < 0
        dp = yc if neg else h - yc
        d = effective_depth_TW(dp, h)
        dv = max(0.9 * dp, 0.72 * h)
        for s, vll in ((1, row.V_ll_pos), (-1, row.V_ll_neg)):
            vu = s * factored_TW(VD, vll)
            vu = max(vu, vu + s * V2)
            if vu <= 0:
                continue
            Vp = P * 1e3 / n_webs * abs(slope) * (1 if slope * s >= 0 else -1)
            Vcw = Vcw_TW(fc, fpc, bw, d, Vp)
            vci = (inf, 0, float("nan"), 0.0)
            for m, mll, vlo, vhi in ((1, row.M_ll_pos, row.V_at_Mpos_lo, row.V_at_Mpos_hi),
                                     (-1, row.M_ll_neg, row.V_at_Mneg_lo, row.V_at_Mneg_hi)):
                Mu = factored_TW(D, mll)
                Mmax = m * (Mu - D) * 1e6
                if m * (Mu + M2) <= 0 or Mmax <= 0:
                    continue
                yt = yb if m > 0 else h - yb
                di = effective_depth_TW(h - yc if m > 0 else yc, h)
                fpe = fpc + m * (P * 1e3 * e_loc - M2 * 1e6) * yt / I
                Mcr = Mcr_TW(fc, fpe, m * D * 1e6 * yt / I, I, yt)
                v = min(Vci_TW(fc, bw * n_webs, di, s * VD * 1e3, s * (factored_TW(VD, vl) - VD) * 1e3, Mmax, Mcr)
                        for vl in (vlo, vhi)) / n_webs
                if v < vci[0]:
                    vci = (v, m, Mcr, Mmax)
            Vc = min(Vcw, vci[0])
            Vs = vu * 1e3 / n_webs / phi - Vc
            avs = max(Vs, 0.0) / (fsy * d)
            vs3 = s * (VD + G_LL_S3 * vll)
            vs3 = max(vs3, vs3 + s * V2) * 1e3 / n_webs
            tau = abs(vs3 - Vp) / (bw * dv)
            s1 = principal_tension(fpc, tau)
            r = ShearResult(row.x, s, vu * 1e3 / n_webs, d, fpc, slope, Vp, Vcw, vci[0], vci[1], vci[2], vci[3],
                            Vc, "Vci" if vci[0] < Vcw else "Vcw", Vs, avs, tau, s1, lim, s1 <= lim)
            if best is None or (r.Av_s_req, r.Vu) > (best.Av_s_req, best.Vu):
                best = r
    if best is None:
        raise ValueError("斷面 x=%s 沒有設計剪力" % row.x)
    return best


def shear_web(Pe: float, section: Section, e: float, fc: float, bw_eff: float, row, L: float,
              n_webs: int = 2, phi: float = PHI_V_TW, fsy: float = 420.0) -> ShearResult:
    """簡支梁拋物線腱（端部偏心 0、跨中 e）任意斷面腹板抗剪。Pe N、e mm、L mm；row＝taiwan_cont_shear_at([L/1000], x, …)。"""
    x = row.x * 1e3
    return shear_section_TW(Pe / 1e3, 4 * e * x * (L - x) / L ** 2, (4 * e / L) * (1 - 2 * x / L), section, row,
                            fc, bw_eff, n_webs, fsy=fsy, phi=phi)


def phiVn(Vc: float, Av_s_provided: float, d: float,
          phi: float = PHI_V_TW, fsy: float = 420.0) -> float:
    """實配箍筋下的設計抗剪 φ(Vc+Vs)，V_c＝min(V_ci, V_cw)。"""
    return phi * (Vc + Av_s_provided * fsy * d)


def Av_s_min_TW(fc: float = None, bw_eff: float = 0.0, fsy: float = 420.0) -> float:
    """台灣最小腹板（剪力）鋼筋 Av/s = 0.345·b′/fsy（mm²/mm）。

    原文（2026-09-20 NLM 核）：§8.20.3 3.「腹板鋼筋最小斷面積應為 Av = 3.5·b′s/fsy
    （b′、s 單位 cm，fsy 單位 kgf/cm²）＝ 0.345·b′s/fsy（MPa 制）」（第八章 p.167，式 8-31）；
    第七章 §7.1.9 1.(2) RC 同式。**兩章均無含 √f'c 之項**。
    fc 保留為相容參數（不影響結果），台灣式與混凝土強度無關。

    🔴 2026-09-20 更正：原式 max(0.2√f'c·b/fsy, 0.35·b/fsy) 有兩個錯——①√f'c 項非台灣規範
    （出自 ACI 318／AASHTO）；②0.2 是 **kgf/cm² 制**係數卻餵 MPa（ACI SI 制為 0.062、
    AASHTO 5.8.2.5 為 0.083），f'c=40 時要求量為明文值的 3.7 倍。
    使用者裁示（2026-09-20）：判定用台灣明文，AASHTO 以 Av_s_min_AASHTO 並列參考。
    """
    return 0.345 * bw_eff / fsy


def Av_s_min_AASHTO(fc: float, bw_eff: float, fy: float = 420.0) -> float:
    """AASHTO LRFD 5.8.2.5 最小剪力鋼筋 Av/s = 0.083√f'c·b_v/f_y（mm²/mm）。參考用，非台灣規範。"""
    return 0.083 * sqrt(fc) * bw_eff / fy


STD_STIRRUP_SPACINGS = (100, 125, 150, 200, 250, 300, 350, 400, 450, 500, 600)


def stirrup_max_spacing_TW(Vs: float, fc: float, bw: float, dv: float, h: float):
    """台灣橋規 §8.20.3 箍筋最大間距與斷面上限（檢核流程_腹板抗剪 STEP 6）。

    Vs 每腹板所需 N。回傳 (s_max mm, 是否減半, 斷面足夠 Vs ≤ 0.66√f'c·b·d_v)。
    V_s ≤ 0.33√f'c·b·d_v → min(0.75h, 600)；超過 → min(0.375h, 300)。
    """
    lim1 = 0.33 * sqrt(fc) * bw * dv
    lim2 = 0.66 * sqrt(fc) * bw * dv
    halved = Vs > lim1
    s_max = min(0.375 * h, 300.0) if halved else min(0.75 * h, 600.0)
    return s_max, halved, Vs <= lim2


def stirrup_pick_spacing(s_allow: float, spacings=STD_STIRRUP_SPACINGS):
    """取不大於 s_allow 的最大標準間距；皆不滿足回傳 None（須改箍筋號數／肢數）。"""
    ok = [s for s in spacings if s <= s_allow + 1e-9]
    return max(ok) if ok else None


def stirrup_zones(xs: list, picks: list, supports: list = None):
    """由逐斷面選定間距產生分區：相鄰取樣點之間取兩端較密者，連續同間距合併。

    xs 由小到大；picks 對應間距（None＝不足）；supports 為支承里程——支承面至第一個取樣點
    沿用該取樣點間距（距支承 d_v 內以 d_v 斷面設計）。回傳 [(x1, x2, s), ...]。
    """
    segs = []
    sup = list(supports or [])
    for i in range(len(xs) - 1):
        if any(xs[i] < sx < xs[i + 1] for sx in sup):
            continue                                   # 跨過支承的區間改由下方支承面處理
        a, b = picks[i], picks[i + 1]
        s = None if (a is None or b is None) else min(a, b)
        segs.append([xs[i], xs[i + 1], s])
    if supports:
        for sx in supports:
            left = [i for i, x in enumerate(xs) if x < sx]
            right = [i for i, x in enumerate(xs) if x > sx]
            if right and (not left or xs[left[-1]] < sx):
                j = right[0]
                segs.append([sx, xs[j], picks[j]])
            if left and (not right or xs[right[0]] > sx):
                j = left[-1]
                segs.append([xs[j], sx, picks[j]])
    segs.sort(key=lambda t: (t[0], t[1]))
    merged = []
    for a, b, s in segs:
        if b - a < 1e-9:
            continue
        if merged and abs(merged[-1][1] - a) < 1e-9 and merged[-1][2] == s:
            merged[-1][1] = b
        else:
            merged.append([a, b, s])
    return [tuple(m) for m in merged]
