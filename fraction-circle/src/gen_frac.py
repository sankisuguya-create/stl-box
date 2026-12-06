"""分数ピース（1/7〜1/12）の生成。

改訂3：外周の半径 24.70→24.80（穴とのすき 0.30→0.20）。辺のすき・先は改訂2のまま。
改訂2（試し刷りの結果）：中心のすきにピースが滑り込み、風車のように回って外周にすきが出た。
  → 先を丸めない（TIP_R 0）、辺のすきを片側 0.15→0.05、外周の半径 24.60→24.70（穴とのすき 0.40→0.30）。
  中心の穴は直径およそ 0.4mm（0.05/sin15°×2）まで小さくなり、ピースが内へ動ける量がほぼ無くなる。
元の盤（Tablero con fracciones）の穴に合わせる。

実測（元の3MFから）
  盤の穴     : 直径 50.00mm（半径 24.99）
  元のピース : 半径 24.60（穴との半径方向のすき 0.40mm）、厚さ 10mm、扇形は角がとがったまま・ピースどうしのすき 0
設計
  外周半径   : 24.60（元と同じ。穴とのすき 0.40mm は元で合っている前提）
  ピースどうし: 半径方向の辺を片側 SIDE_GAP ずつ内へ寄せる（n 枚並べた時の辺どうしのすき 2*SIDE_GAP）。
                1/12 は中心角 30°。辺が δ 太ると、ピースは δ/sin(15°)≈3.9δ 外へ押し出される。
                元のように「すき 0」だと、1層目のつぶれ（0.1mm 程度）だけで 0.4mm のすきを使い切り、穴に入らない。
  中心の先端 : 辺を寄せると先端は自然に中心から離れる（とがった先が中心でぶつからない）。さらに半径 TIP_R で丸める
  面取り     : 下の縁 CHAMFER_B（1層目のつぶれを打ち消す）、上の縁 CHAMFER_T（手ざわり・入れやすさ）
  文字       : 上面に「1／n」を縦に彫る（深さ TEXT_DEPTH）。単色でも読める。外向きが上
"""
import math, sys
import numpy as np
import manifold3d as mf
from shapely.geometry import Polygon, MultiPolygon, box
from shapely.ops import unary_union
from shapely import affinity
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

R = 24.80
THICK = 10.0
SIDE_GAP = 0.05
TIP_R = 0.0
CHAMFER_B = 0.4
CHAMFER_T = 0.5
TEXT_DEPTH = 0.6
FONT = FontProperties(fname='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf')
SEG = 256


def sector(n, inset=0.0):
    """中心角 360/n の扇形（+x 方向が中央）。inset は外周・辺を内へ寄せる量"""
    half = math.pi / n
    pts = [(0, 0)] + [((R) * math.cos(a), (R) * math.sin(a)) for a in np.linspace(-half, half, SEG // n + 8)]
    P = Polygon(pts)
    # 辺を SIDE_GAP 寄せる：辺に平行な半平面の共通部分
    big = 100
    for s in (-1, 1):
        a = s * half
        nx, ny = math.sin(a) * s, -math.cos(a) * s  # 内向きの法線
        # 辺 (0,0)-(cos a, sin a) を内向きに SIDE_GAP ずらした直線の内側
        d = SIDE_GAP
        c = (nx * d, ny * d)
        t = (math.cos(a), math.sin(a))
        hp = Polygon([(c[0] - t[0] * big, c[1] - t[1] * big), (c[0] + t[0] * big, c[1] + t[1] * big),
                      (c[0] + t[0] * big + nx * big, c[1] + t[1] * big + ny * big),
                      (c[0] - t[0] * big + nx * big, c[1] - t[1] * big + ny * big)])
        P = P.intersection(hp)
    # 先端を丸める（内へ縮めて戻す）
    if TIP_R: P = P.buffer(-TIP_R, join_style=1).buffer(TIP_R, join_style=1, resolution=16)
    if inset:
        P = P.buffer(-inset, join_style=2)
    return P


def text_shape(n):
    """「1」・横線・「n」を縦に積んだ形。+x が上（外向き）"""
    half = math.pi / n
    rc = R * 0.58                                  # 文字の中心の半径
    width = 2 * rc * math.sin(half) - 2.6          # その半径での幅（両側に余白）
    h = min(6.0, max(3.4, width / (0.62 * len(str(n)) + 0.1)))
    def glyph(s):
        tp = TextPath((0, 0), s, size=h, prop=FONT)
        polys = [Polygon(p) for p in tp.to_polygons() if len(p) >= 3]
        # 偶奇で穴を作る（0・6・8・9 の穴）
        polys.sort(key=lambda p: -p.area)
        shape = None
        for p in polys:
            p = p.buffer(0)
            shape = p if shape is None else (shape.difference(p) if shape.contains(p) else shape.union(p))
        minx, miny, maxx, maxy = shape.bounds
        return affinity.translate(shape, -(minx + maxx) / 2, -(miny + maxy) / 2), (maxx - minx), (maxy - miny)
    one, w1, h1 = glyph('1')
    den, wd, hd = glyph(str(n))
    gap = 1.0
    bar_t = 0.9
    bar_w = max(w1, wd) + 1.2
    total = h1 + gap + bar_t + gap + hd
    y = total / 2
    parts = [affinity.translate(one, 0, y - h1 / 2)]
    y -= h1 + gap
    parts.append(box(-bar_w / 2, y - bar_t, bar_w / 2, y))
    y -= bar_t + gap
    parts.append(affinity.translate(den, 0, y - hd / 2))
    shape = unary_union(parts)
    # 文字の上を +x（外向き）にそろえ、中心を rc に置く
    shape = affinity.rotate(shape, -90, origin=(0, 0))
    return affinity.translate(shape, rc, 0), h


def to_cs(P):
    geoms = P.geoms if isinstance(P, MultiPolygon) else [P]
    loops = []
    for g in geoms:
        loops.append(np.array(g.exterior.coords[:-1]))
        for i in g.interiors:
            loops.append(np.array(i.coords[:-1]))
    return mf.CrossSection([l.tolist() for l in loops], mf.FillRule.EvenOdd)


def slab(P, z0, z1):
    return mf.Manifold.extrude(to_cs(P), z1 - z0).translate((0, 0, z0))


def piece(n):
    full = sector(n)
    bot = sector(n, CHAMFER_B)
    top = sector(n, CHAMFER_T)
    # 面取りは凸包でつなぐ（扇形は凸）
    lo = mf.Manifold.hull(slab(bot, 0, 0.001) + slab(full, CHAMFER_B, CHAMFER_B + 0.001))
    mid = slab(full, CHAMFER_B, THICK - CHAMFER_T)
    hi = mf.Manifold.hull(slab(full, THICK - CHAMFER_T - 0.001, THICK - CHAMFER_T) + slab(top, THICK - 0.001, THICK))
    body = lo + mid + hi
    t, h = text_shape(n)
    body = body - slab(t, THICK - TEXT_DEPTH, THICK + 1)
    return body, full, t, h


def to_trimesh(m):
    import trimesh
    me = m.to_mesh()
    return trimesh.Trimesh(np.array(me.vert_properties)[:, :3], np.array(me.tri_verts))


if __name__ == '__main__':
    import trimesh
    out = sys.argv[1]
    report = []
    for n in [7, 8, 9, 10, 12]:
        body, full, t, h = piece(n)
        tm = to_trimesh(body)
        assert tm.is_watertight, n
        tm.export(f'{out}/fraction_1-{n}_piece.stl')
        # 1組（n 枚）を、組んだ円の形で並べた検査用の配置（すきの確認）と、印刷用の並べ方
        half = math.pi / n
        ring = []
        for i in range(n):
            ring.append(to_trimesh(body.rotate((0, 0, math.degrees(2 * half * i)))))
        R_ring = trimesh.util.concatenate(ring)
        # 印刷用：扇形を横に並べる（向きを交互に変えて詰める）
        lay = []
        cols = 4 if n <= 8 else 5
        for i in range(n):
            b = body.rotate((0, 0, 90 if i % 2 == 0 else -90))
            bb = to_trimesh(b).bounds
            col, row = i % cols, i // cols
            x = col * (bb[1][0] - bb[0][0] + 4) - bb[0][0]
            y = row * (R + 4) - bb[0][1]
            lay.append(to_trimesh(b.translate((x, y, 0))))
        L = trimesh.util.concatenate(lay)
        L.export(f'{out}/fraction_1-{n}_set.stl')
        # すきの検査：並べた円の外接半径、隣どうしの辺の距離
        rmax = np.linalg.norm(R_ring.vertices[:, :2], axis=1).max()
        report.append((n, round(rmax, 3), round(full.area, 2), round(math.pi * R * R / n, 2), round(h, 2), round(tm.volume / 1000, 2)))
    print('n, 組んだ円の最大半径, ピース面積, 理想面積, 文字の高さ, 体積cm3')
    for r in report:
        print(r)
