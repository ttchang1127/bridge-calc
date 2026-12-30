#!/usr/bin/python3
"""Specification-based checks for Taiwan flexure/load factors (run as a script)."""
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bridgecalc.loads import combinations
from bridgecalc.influence_cont import factored
from bridgecalc.flexure import beta1
from bridgecalc.continuous import flexural_strength_T

def near(a, b, tol=0.001):
    assert abs(a-b) <= max(abs(b)*tol, 1e-9), (a, b)

def test_combination_tw(): near(combinations(800, 200, 500)["Strength_TW"], 2385.5)
def test_combination_dead_favourable(): near(factored(-1000, 0, 500, True), 185.5)
def test_combination_dead_adverse(): near(factored(-1000, 0, -500, False), -2385.5)
def test_beta1():
    for fc, ex in ((20,.85),(28,.8471),(50,.6877),(70,.65)): near(beta1(fc), ex, .0001)
def test_rect_simple40():
    r=flexural_strength_T(21280,1860,40,8000,250,8000,1880,1)
    near(r.fps,1814.9); near(r.a,142.0); near(r.Mn,69811.8); near(r.phi,.95)
def test_T_pier():
    r=flexural_strength_T(10640,1860,40,1400,200,700,1975,1)
    near(r.fps,1737.4); near(r.index,.2482); near(r.Mn,31996.6); assert not r.over_reinforced

def test_over_rect():
    r=flexural_strength_T(12000,1860,40,1000,2000,1000,1500,1)
    near(r.index,.321); near(r.Mn,20468.4); assert r.over_reinforced

def test_over_T():
    r=flexural_strength_T(20000,1860,40,1400,200,700,1975,1)
    near(r.index,.5033); near(r.Mn,33764.0); assert r.over_reinforced
    assert r.ok                                          # §8.18.1：改用上限式，強度夠就通過
    assert not flexural_strength_T(20000,1860,40,1400,200,700,1975,33764.0).ok   # φ 0.95 後不足

def test_member_phi():
    assert flexural_strength_T(21280,1860,40,8000,250,8000,1880,1,member="廠製預鑄").phi == 1.0
    try: flexural_strength_T(21280,1860,40,8000,250,8000,1880,1,member="bad")
    except ValueError: pass
    else: raise AssertionError("invalid member accepted")

def test_min_steel():
    fr=1.99*math.sqrt(40/0.0980665)*0.0980665
    near(fr,3.941)
    near(min(1.2*10,4/3*6),8); near(min(1.2*10,4/3*9),12)

def test_staged_uses_same_factors():
    from bridgecalc.staging import staged_envelope
    from bridgecalc.influence_cont import taiwan_cont_envelope
    rows=taiwan_cont_envelope([40,40],120,20,2,n_per_span=4)
    st=staged_envelope([40,40],rows,120,0.5)
    m=next(i for i,r in enumerate(rows) if abs(r.x-20)<1e-9); p=next(i for i,r in enumerate(rows) if abs(r.x-40)<1e-9)
    # 跨中 t1：各跨簡支自重 120×40²/8＝24,000（全為不利）；墩頂長期：λ×M_II，M_II＝−120×40²/8
    assert rows[m].M_ll_pos>0 and rows[p].M_ll_neg<0
    near(st[m].Mu_pos,1.3*(24000+rows[m].M_dw)+2.171*rows[m].M_ll_pos)
    near(st[p].Mu_neg,1.3*(-0.5*24000+rows[p].M_dw)+2.171*rows[p].M_ll_neg)
    # λ＝1（長期＝一次成形）時，負彎矩回到基礎包絡
    near(staged_envelope([40,40],rows,120,1)[p].Mu_neg,rows[p].Mu_neg)

for name, fn in sorted(globals().copy().items()):
    if name.startswith("test_"):
        fn()
        print("PASS", name)

# Regression coverage for explicit web width and code-controlled compression cap.
from bridgecalc.model import Section, Tendon
from bridgecalc.flexure import flexural_strength


def test_simple_flange_requires_bw():
    sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
    t = Tendon(8, 19, 1109)
    r = flexural_strength(t, sec, 40, 1400, 200, 1975, 1000, 0, 0)
    assert not r.in_flange and not r.ok


def test_simple_flange_bw_matches_T():
    sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
    t = Tendon(8, 19, 1109)
    r = flexural_strength(t, sec, 40, 1400, 200, 1975, 1000, 0, 0, bw=700)
    rt = flexural_strength_T( t.Aps, t.fpu, 40, 1400, 200, 700, 1975, 1000)
    near(r.Mn, rt.Mn); near(r.c, rt.c); near(r.phiMn, rt.phiMn)


def test_over_reinforced_can_pass_if_capacity_sufficient():
    sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
    t = Tendon(25, 19, 1109)
    r = flexural_strength(t, sec, 40, 1000, 2000, 1880, 100, 0, 0)
    assert r.over_reinforced and r.ok

def test_simple_flange_under_limit_hand_value():
    """簡支有翼板、未超筋：4 束×19 股（Aps 10,640），手算 Mn 31,996.6（同中墩斷面）。"""
    sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
    r = flexural_strength(Tendon(4, 19, 1109), sec, 40, 1400, 200, 1975, 1000, 0, 0, bw=700)
    assert not r.over_reinforced
    near(r.Mn, 31996.6)


def test_lower_limit_uses_TW_fr():
    """fr＝1.99√(fc/0.0980665)×0.0980665＝3.941 MPa（§8.18.2）；Pe＝0 時 1.2Mcr＝1.2×Sb×3.941。"""
    sec = Section(A=5.065e6, I=3.287e12, yb=1329, h=2100)
    r = flexural_strength(Tendon(8, 19, 1109), sec, 40, 8000, 250, 1880, 1e6, 0, 0)
    near(r.lower_bound, 1.2 * 3.287e12 / 1329 * 3.9414 / 1e6)


for _name, _fn in sorted(globals().copy().items()):
    if _name.startswith('test_'):
        _fn()
        print('PASS', _name)
