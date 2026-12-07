"""ます型の枠（6×10×1.5cm）を5枚、寝かせて（長い辺を下に）横一列にしまうケース。

改訂2：寝かせる向きに変更。寝かせるとレールが横向きになり、ブロックは上下・前後に動けず、
レールに沿った方向はケースの壁がふさぐので、持ち歩いて揺れても跳ね出ない（蓋は不要）。
取り出す時は枠の両端（ブロックの出入り口）を親指と小指でふさいで持つので、落ちない。


枠は「ます」として立てる向き（ブロックを入れたまましまえる：底の凸で下に抜けず、レールで倒れない）。
- 溝：幅 15.6mm（枠の厚さ15＋片側0.3）。仕切りの凸は長い壁から内へ4mm、厚さ4mm（枠どうしの間が4mm）
- 内側：長さ 94 × 幅 61mm（枠の幅60＋片側0.5）。壁の高さ 80mm（枠の上20mmが出る。左右の端からつまむ、または底の穴から押し上げる）
- 仕切りの凸の、内側へ向いた2つの角は半径1.5mmの丸み
- 底の押し上げ穴（改訂3）：13×22mmの長円を、奥・手前に交互にずらして配置。旧：枠の左右の壁の真下に1つずつ（真ん中を押すとブロックだけが上がるので、壁の下）
- 仕切りの上端は斜めに面取り（枠を差し込む時の案内）
- 蓋：上からかぶせる。天井の内側が枠の上端の0.5mm上（歩いて揺れても、枠もブロックも0.5mmしか浮かない）。ケースの壁に12mmかぶさる
印刷：ケースは底を下に、蓋は天井を下に。サポート不要。
"""
import sys, math
import numpy as np
import manifold3d as mf
from shapely.geometry import box, Point
from shapely.ops import unary_union
from shapely import affinity
sys.path.insert(0, '.')
import gen_masu as G

N = 5
FT = G.DEPTH            # 枠の厚さ 15
FW = G.IW + 2 * G.WALL  # 枠の幅 60
FH = G.IH               # 枠の高さ 100
SLOT = FT + 2 * 0.3
RIB_T, RIB_D = 4.0, 4.0
CLR_W = 0.5
WALL, FLOOR, H = 2.4, 2.0, 40.0   # 壁の高さ 40mm（寝かせた枠の高さ60mmのうち、上20mmが出る）
IL = N * SLOT + (N - 1) * RIB_T
IWD = FH + 2 * CLR_W            # 寝かせた枠の長さ 100＋片側0.5
HOLE_W, HOLE_L = 13.0, 22.0    # 押し上げ穴（溝の幅方向13 × 奥行き方向22の長円）。改訂3で小指が入る大きさに
HOLE_SHIFT = 18.0               # 穴を中央から奥・手前へ交互にずらす量（隣の穴と横に並ばず、底が弱くならない）
CH = 2.0                        # 仕切りの上端の面取り
RIB_R = 1.5                     # 仕切りの凸の、内側へ向いた2つの角の丸み（枠との当たりと摩擦をやわらげる）


def slab(P, z0, z1): return G.slab(P, z0, z1)


def case():
    OL, OW = IL + 2 * WALL, IWD + 2 * WALL
    c = G.chamfered_box(OL, OW, H)
    c = c - slab(box(WALL, WALL, WALL + IL, WALL + IWD), FLOOR, H + 1)
    for i in range(N - 1):
        x0 = WALL + (i + 1) * SLOT + i * RIB_T
        for y0 in (WALL - 0.01, WALL + IWD - RIB_D):
            # 断面：内側へ向いた2つの角を半径 RIB_R で丸める（壁側は壁の中へ2mm埋めて、丸めが表に出ないようにする）
            if y0 < WALL:
                prof = box(x0, y0 - 2, x0 + RIB_T, y0 + RIB_D + 0.01)
            else:
                prof = box(x0, y0, x0 + RIB_T, y0 + RIB_D + 2)
            prof = prof.buffer(-RIB_R, join_style=1).buffer(RIB_R, join_style=1, resolution=16)
            rib = slab(prof, FLOOR - 0.5, H - CH)
            # 上端は内側へ向けて斜め（枠を差し込む時に滑り込む）
            top = mf.Manifold.hull(slab(prof, H - CH - 0.5, H - CH - 0.49) +
                                   (slab(box(x0, WALL - 0.01, x0 + RIB_T, WALL + 0.4), H - 0.01, H) if y0 < WALL else
                                    slab(box(x0, WALL + IWD - 0.4, x0 + RIB_T, WALL + IWD + 0.01), H - 0.01, H)))
            c = c + rib + top
    # 押し上げ穴：各溝の中央、枠の左右の壁の真下
    for i in range(N):
        cx = WALL + i * (SLOT + RIB_T) + SLOT / 2
        for cy in (WALL + IWD / 2 + (HOLE_SHIFT if i % 2 == 0 else -HOLE_SHIFT),):   # 1・3・5番目は奥、2・4番目は手前
            r = HOLE_W / 2                               # 長円：幅 HOLE_W、長さ HOLE_L（奥行き方向）
            hole = unary_union([box(cx - r, cy - HOLE_L / 2 + r, cx + r, cy + HOLE_L / 2 - r),
                                Point(cx, cy - HOLE_L / 2 + r).buffer(r, 32), Point(cx, cy + HOLE_L / 2 - r).buffer(r, 32)])
            c = c - slab(hole, -1, FLOOR + 1)
    return c


LID_CLR = 0.3        # 蓋の内側とケースの外側のすき（片側）
LID_SKIRT = 12.0     # 蓋がケースの壁にかぶさる深さ
LID_GAP = 0.5        # 蓋の天井と枠の上端のすき（歩いて揺れても枠・ブロックは0.5mmしか浮かない）
LID_T = 2.0          # 蓋の壁と天井の厚さ


def lid():
    """上からかぶせる蓋。天井の内側が枠の上端の0.5mm上に来る。印刷は天井を下にして"""
    OL, OW = IL + 2 * WALL, IWD + 2 * WALL
    il, iw = OL + 2 * LID_CLR, OW + 2 * LID_CLR
    inner_h = LID_SKIRT + (FLOOR + FH - H) + LID_GAP          # かぶさる深さ＋枠が出る高さ＋すき
    outer = G.chamfered_box(il + 2 * LID_T, iw + 2 * LID_T, inner_h + LID_T)
    # 天井を下（z=0）にした向きで作る：内側の空間は z=LID_T から上
    cav = slab(box(LID_T, LID_T, LID_T + il, LID_T + iw), LID_T, inner_h + LID_T + 1)
    return outer - cav, inner_h


if __name__ == '__main__':
    out = sys.argv[1]
    t = G.to_tm(case()); assert t.is_watertight
    t.export(f'{out}/masu_case_5.stl')
    print('case', (t.bounds[1] - t.bounds[0]).round(1), round(t.volume / 1000, 1), 'cm3', 'inner', IL, IWD)
    L, ih = lid(); tl = G.to_tm(L); assert tl.is_watertight
    tl.export(f'{out}/masu_case_5_lid.stl')
    print('lid', (tl.bounds[1] - tl.bounds[0]).round(1), round(tl.volume / 1000, 1), 'cm3', 'inner h', ih)
