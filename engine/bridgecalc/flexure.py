"""臺灣公路橋梁設計規範 109.01 §7.3.2、§8.14、§8.15、§8.18 抗彎。

本函式只適用握裹預力鋼腱及矩形/T 形壓力區；非握裹鋼腱式(8-18)及非預力拉力筋式(8-13A/8-14A)不適用。
單位：力 N、長度 mm、應力 MPa；彎矩 kN·m。
"""
from dataclasses import dataclass
from math import sqrt
from .model import Section, Tendon
from .loads import G_TW, G_TW_LL

@dataclass
class FlexureResult:
    beta1: float
    c: float
    in_flange: bool
    a: float
    fps: float
    Mn: float
    eps_t: float
    phi: float
    phiMn: float
    CR: float
    Mcr: float
    lower_bound: float
    ok: bool
    index: float
    index_limit: float
    over_reinforced: bool
    member: str

def beta1(fc: float) -> float:
    """§7.3.2: β1=.85，fc 每超過 27.6 MPa 6.9 MPa 減 .05，下限 .65。"""
    return max(0.65, 0.85 - 0.05 * max(0.0, fc - 27.6) / 6.9)

def _phi(member):
    if member == "後拉場鑄": return 0.95
    if member == "廠製預鑄": return 1.0
    raise ValueError("member 僅可為『後拉場鑄』或『廠製預鑄』")

def flexural_strength(tendon: Tendon, section: Section, fc: float,
                      b_eff: float, hf: float, dp: float,
                      Mu_kNm: float, Pe: float, e: float,
                      dt: float = None, member: str = "後拉場鑄", bw: float = None) -> FlexureResult:
    """握裹預力鋼腱極限抗彎；非握裹式(8-18)及非預力筋式(8-13A/8-14A)不適用。"""
    phi = _phi(member)
    Aps, fs = tendon.Aps, tendon.fpu
    b1 = beta1(fc)
    p = Aps / (b_eff * dp)
    gamma = 0.28  # §8.14 低鬆弛握裹鋼腱；不適用非握裹鋼腱
    fsu = fs * (1.0 - gamma / b1 * (p * fs / fc))
    a_rect = Aps * fsu / (0.85 * fc * b_eff)
    bw_missing = False
    if a_rect <= hf:
        flanged = False
        a = a_rect
        idx = p * fsu / fc
        rawMn = Aps * fsu * dp * (1 - 0.6 * idx) / 1e6
        bcomp = b_eff
        flange_m = 0.0
    else:
        flanged = True
        # 翼板受壓時必須明確提供腹板寬 bw.
        bw_missing = bw is None
        bw = b_eff if bw_missing else min(float(bw), b_eff)
        Asf = 0.85 * fc * (b_eff - bw) * hf / fsu
        Asr = Aps - Asf
        idx = Asr * fsu / (bw * dp * fc)
        a = (Aps * fsu - 0.85 * fc * (b_eff - bw) * hf) / (0.85 * fc * bw)
        rawMn = (Asr * fsu * dp * (1 - 0.6 * idx)
                 + 0.85 * fc * (b_eff - bw) * hf * (dp - 0.5 * hf)) / 1e6
        bcomp = bw
        flange_m = 0.85 * fc * (b_eff - bw) * hf * (dp - 0.5 * hf) / 1e6
    limit = 0.36 * b1
    over = idx > limit
    if over:
        rawMn = ((0.36 * b1 - 0.08 * b1 * b1) * fc * bcomp * dp * dp / 1e6) + flange_m
    c = a / b1
    dt = dp if dt is None else dt
    eps_t = (dt - c) / c * 0.003 if c else float("inf")
    phiMn = phi * rawMn
    CR = phiMn / Mu_kNm if Mu_kNm else float("inf")
    fr = 1.99 * sqrt(fc / 0.0980665) * 0.0980665
    fcpe = Pe / section.A + Pe * e / section.Sb
    Mcr = section.Sb * (fr + fcpe) / 1e6
    lower = min(1.2 * Mcr, 4.0 / 3.0 * Mu_kNm)
    ok = phiMn >= Mu_kNm and phiMn >= lower and not bw_missing
    return FlexureResult(b1, c, not flanged, a, fsu, rawMn, eps_t, phi, phiMn, CR,
                         Mcr, lower, ok, idx, limit, over, member)
