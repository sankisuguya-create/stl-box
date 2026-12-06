"""1Lます型の分数ブロック（縦＝かさ、横＝長さ）。

改訂14：「1」のブロック（枠いっぱい、正面に「1」）を追加。
改訂13：内寸の長さを 9cm→10cm に（1m の 1/10 の縮尺）。枠の外側 6×10×1.5cm。
改訂12：数字の高さの上限を 9mm（1/6 と同じ）に。
改訂11：底の凸の高さを凹と同じ 2.2mm に戻す（1.6 では 0.6mm 下にはみ出す）。
改訂10：縦横3/4（枠の外側 6×9×1.5cm、ブロック 4.5×(9/n)×1.2cm）。v8 の面取り・色の線を外す。
       底の凸を 0.9×1.6 に縮め、凹とのすきを横0.5・高さ0.6・奥行き0.5に。連結ピンを幅4mmに（壁が細くなったため）。
改訂9：文字の部品を彫りより周り0.15mm太らせ、白文字と彫りのすきを重なりで隠す。
改訂8：ブロックの上下の辺を1mm面取り（前後とも）し、正面の上下の辺の内側に文字と同じ色の線。積んでも境目が見える。
改訂7：ブロックを前後対称に（前後どちら向きでも枠に入る）。凹は前後に2mmずつ残した中だけ、枠の凸もその間。文字は正面だけ（改訂7bで裏の文字を外した）。
改訂6：上端の凸をやめ、両端に穴、別の角ピン2本でつなぐ（凸が「1」の区切りを誤認させないため）。
改訂5：寸法をきりのよい cm に。枠の外側 8×12×1.5cm（内側 6×12cm）、ブロック 6×(12/n)×1.2cm。
改訂4：左右の壁に V字のレール、ブロックの側面に V字の溝（直立させても手前に倒れない）。ブロックは上から差し込む。
改訂3：凹はブロックの正面2mmを残して奥側だけに、枠の凸も前2.2mmを空ける（正面から凸凹が見えない）。
      文字は別の色の部品（_text.stl）。印刷は正面を下にした向き（_body.stl と _text.stl を一緒に読み込む）。
改訂2：枠の底を無くし（上と同じく開く）、底の直上の左右の壁に凸、ブロックの下の左右の角に凹。


枠  : 内側 横60×縦144mm。奥の板・左右の壁・底があり、前と上が開いている。
      縦に立てると 1L ます、横に寝かせると 1m のテープ（数直線）。
      左の壁の正面に「1L」（立てて読む）、右の壁の正面に「1m」（寝かせて読む）と、上端の目もり線を彫る。
      上端に凸（2つ）、底の外側に凹（2つ）があり、2つ目の枠をつなぐと 1 をこえる分数（1と2/3L・5/4m）を表せる。
      2つ目の枠は文字が「2L」「2m」。
ブロック: 横59.6、高さ (144−0.3)/n、厚さ12。正面に「1/n」を彫る。
      n枚積んで上に0.3mm余る（積み重ねの誤差の逃げ）。左右は片側0.2mm。
      下の縁0.4mm・上の縁0.5mm の面取り（1層目のつぶれ・手ざわり）。
印刷 : 枠もブロックも、奥（裏）の面を下にしてそのまま。サポート不要。
"""
import math, sys
import numpy as np
import manifold3d as mf
from shapely.geometry import Polygon, MultiPolygon, box
from shapely.ops import unary_union
from shapely import affinity
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

IW, IH = 45.0, 100.0        # 内寸 4.5cm×10cm（改訂13：長さ10cm＝1mの1/10の縮尺。改訂10の9cmは約1/11.1だった）
BACK = 3.0                  # 奥の板（奥行き 3.0+12.0＝1.5cm）
WALL = 7.5                  # 左右の壁（外側の横を 6cm に）
FLOOR = 0.0                 # 底は無し（上も下も開いて、つないだ枠がひと続きのテープになる）
BUMP_X, BUMP_Y = 0.9, 2.2   # 改訂11：高さは凹と同じ 2.2（ブロックは凹の天井が凸に乗って止まるので、凸が低いとその差だけ下にはみ出す）。横は縮めたまま。 底の直上、左右の壁から内へ出す凸（ブロックが下へ抜けない）。改訂10で 1.2×2.0 から縮めた（凹とぴったりで、ブロックが凸に乗って上にはみ出たため）
BUMP_ZGAP = 0.5             # 凸と凹の奥行き方向のすき（片側）。改訂10で 0.2 から広げた
NOTCH_X, NOTCH_Y = 1.2, 2.2 # ブロックの凹（v7 で刷ったものと同じ）。凸との横のすき 0.5、高さのすき 0（下端がそろう）
NOTCH_FIT = 0.2             # ブロックの下の角の凹は、凸より 0.2 大きい
SKIN = 2.0                  # 凹をブロックの正面側に貫通させず、正面の厚さ2mmを残す（正面から凸凹が見えない）
RAIL_D = 1.2                # 左右の壁のレール（断面がV字＝45°で、サポート無しで刷れる）。壁から内へ出す量
RAIL_FIT = 0.2              # ブロックの溝はレールより周り 0.2 大きい
EDGE_C = 0.0                # ブロックの上下の辺（前後とも）の面取り。積むと継ぎ目に幅2mmのV字の谷ができ、ブロックの境目が見える
LINE_W = 0.0                # 面取りのすぐ内側に、文字と同じ色の線（上下の辺、正面だけ）。幅0.8mm＝2本の線
INLAY_GROW = 0.15           # 文字の部品を彫りより周り0.15mm太らせる（すき隠し）
TXT_MAX = 9.0               # 数字の高さの上限（1/6 の大きさ）。大きいブロックでも字を大きくしすぎない
TXT_D = 0.6                 # 文字の深さ。別の色の「はめ込み」部品と同じ厚さ（0.2mm層で3層）
BT = 12.0                   # ブロックの厚さ
DEPTH = BACK + BT           # 枠の奥行き（ブロックの正面と枠の正面がそろう）
SIDE = 0.2                  # ブロックの左右のすき（片側）
STACK = 0.3                 # n枚積んだ時に上に余る量
CH_B, CH_T = 0.5, 0.5   # 前後対称にするため上下とも0.5（下は1層目のつぶれも打ち消す）
TXT_D = 0.6
PEG_W, PEG_L, PEG_T, PEG_FIT = 4.0, 6.0, 6.0, 0.2   # 連結の凸（幅・長さ・厚さ）と、凹のすき
FONT = FontProperties(fname='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf')


def text_poly(s, h):
    tp = TextPath((0, 0), s, size=h, prop=FONT)
    polys = sorted([Polygon(p).buffer(0) for p in tp.to_polygons() if len(p) >= 3], key=lambda p: -p.area)
    shape = None
    for p in polys:
        shape = p if shape is None else (shape.difference(p) if shape.contains(p) else shape.union(p))
    minx, miny, maxx, maxy = shape.bounds
    return affinity.translate(shape, -(minx + maxx) / 2, -(miny + maxy) / 2)


def frac_poly(n, h):
    one, den = text_poly('1', h), text_poly(str(n), h)
    gap, bt = 0.18 * h, max(0.8, 0.16 * h)
    w = max(den.bounds[2] - den.bounds[0], one.bounds[2] - one.bounds[0]) + 0.3 * h
    h1 = one.bounds[3] - one.bounds[1]; hd = den.bounds[3] - den.bounds[1]
    tot = h1 + gap + bt + gap + hd; y = tot / 2
    parts = [affinity.translate(one, 0, y - h1 / 2)]; y -= h1 + gap
    parts.append(box(-w / 2, y - bt, w / 2, y)); y -= bt + gap
    parts.append(affinity.translate(den, 0, y - hd / 2))
    return unary_union(parts), tot


def to_cs(P):
    geoms = P.geoms if isinstance(P, MultiPolygon) else [P]
    loops = []
    for g in geoms:
        loops.append(np.array(g.exterior.coords[:-1]).tolist())
        for i in g.interiors: loops.append(np.array(i.coords[:-1]).tolist())
    return mf.CrossSection(loops, mf.FillRule.EvenOdd)


def slab(P, z0, z1):
    return mf.Manifold.extrude(to_cs(P), z1 - z0).translate((0, 0, z0))


def chamfered_box(w, h, t):
    full = box(0, 0, w, h)
    lo = mf.Manifold.hull(slab(box(CH_B, CH_B, w - CH_B, h - CH_B), 0, 0.001) + slab(full, CH_B, CH_B + 0.001))
    mid = slab(full, CH_B, t - CH_T)
    hi = mf.Manifold.hull(slab(full, t - CH_T - 0.001, t - CH_T) + slab(box(CH_T, CH_T, w - CH_T, h - CH_T), t - 0.001, t))
    return lo + mid + hi


def rail_profile(left=True):
    """レールの断面（x, z）。奥行きの中央、壁の内面から RAIL_D 出る三角形"""
    zc = BACK + BT / 2
    if left:
        return Polygon([(WALL - 0.5, zc - RAIL_D - 0.5), (WALL + RAIL_D, zc), (WALL - 0.5, zc + RAIL_D + 0.5)])
    x = WALL + IW
    return Polygon([(x + 0.5, zc - RAIL_D - 0.5), (x - RAIL_D, zc), (x + 0.5, zc + RAIL_D + 0.5)])


def along_y(P, y0, y1):
    """(x, z) の断面を y 方向に y0〜y1 だけ伸ばす"""
    Q = affinity.scale(P, 1, -1, origin=(0, 0))          # 回転で z' = -y になるので、z を負にしておく
    return mf.Manifold.extrude(to_cs(Q), y1 - y0).rotate((-90, 0, 0)).translate((0, y0, 0))


def prism_x(tri, w):
    """(y, z) の三角形を x 方向に −1〜w+1 まで伸ばした角柱"""
    import trimesh
    pts = [(x, y, z) for x in (-1, w + 1) for (y, z) in tri]
    hull = trimesh.convex.convex_hull(np.array(pts))
    return mf.Manifold(mf.Mesh(np.array(hull.vertices, dtype=np.float32), np.array(hull.faces, dtype=np.uint32)))


def block_marks(n):
    """正面の文字と上下の線（別の色の部品と、本体の彫りの両方に使う形）"""
    w, h = IW - 2 * SIDE, (IH - STACK) / n
    m = 1.5                                    # 上下の余白（改訂10：v8 の線を外した）
    dh = min(TXT_MAX, (h - 2 * m) / 2.7)
    if n == 1:     # 「1」のブロック（枠いっぱい）。分数ではなく「1」とだけ書く
        dh = TXT_MAX
        fp = text_poly('1', dh)
    elif dh < 6.0:   # 低いブロック（1/8・1/12）は縦に積むと字が小さくなるので、横に「1/12」と書く
        dh = min(TXT_MAX, h - 2 * m)
        fp = text_poly('1/%d' % n, dh)
    else:
        fp, tot = frac_poly(n, dh)
    fp = affinity.translate(fp, w / 2, h / 2)
    lines = unary_union([box(0.8, EDGE_C, w - 0.8, EDGE_C + LINE_W), box(0.8, h - EDGE_C - LINE_W, w - 0.8, h - EDGE_C)])
    return (unary_union([fp, lines]) if LINE_W > 0 else fp), dh


def block(n):
    w, h = IW - 2 * SIDE, (IH - STACK) / n
    b = chamfered_box(w, h, BT)
    # 上下の辺の面取り（前後とも＝前後対称のまま）
    c = EDGE_C
    tris = () if c <= 0 else ([(-0.01, BT - c), (c, BT + 0.01), (-0.01, BT + 0.01)], [(h + 0.01, BT - c), (h - c, BT + 0.01), (h + 0.01, BT + 0.01)],
                [(-0.01, c), (c, -0.01), (-0.01, -0.01)], [(h + 0.01, c), (h - c, -0.01), (h + 0.01, -0.01)])
    for tri in tris:
        b = b - prism_x(tri, w)
    # 下の左右の角に凹（枠の底の凸がはまる）。どのブロックが一番下に来てもよいよう、全ブロックに付ける
    nx, ny = NOTCH_X, NOTCH_Y
    for x0 in (-1, w - nx):
        b = b - slab(box(x0, -1, x0 + nx + 1 if x0 < 0 else w + 1, ny), SKIN, BT - SKIN)   # 前後とも厚さ2mmを残す（前後対称）
    # 左右の側面に、レールが通る V字の溝（上から下まで）
    for left in (True, False):
        g = affinity.translate(rail_profile(left).buffer(RAIL_FIT, join_style=2), -(WALL + SIDE), -BACK)
        b = b - along_y(g, -1, h + 1)
    fp, dh = block_marks(n)
    return b - slab(fp, BT - TXT_D, BT + 1), h, dh   # 文字と線は正面だけ（形は前後対称のまま）


def block_inlay(n):
    """文字の部品（別の色）。ブロックの彫りとぴったり同じ形・同じ位置"""
    fp, dh = block_marks(n)
    # 彫りより周り INLAY_GROW だけ太らせる。2つの部品のわずかな位置ずれや、本体の穴の縮みで出るすきを、
    # 重なりで隠す（重なった所は、スライサーが一方の部品に割り当てる）
    return slab(fp.buffer(INLAY_GROW, join_style=2), BT - TXT_D, BT)


def face_down(m):
    """正面を下にして印刷する向き（x 軸まわりに180°回し、底を z=0 に）"""
    return m.rotate((180, 0, 0)).translate((0, 0, BT))


def frame(k):
    """k=1 なら「1L」「1m」、k=2 なら「2L」「2m」"""
    OW, OH = IW + 2 * WALL, IH + FLOOR
    outer = chamfered_box(OW, OH, DEPTH)
    cavity = slab(box(WALL, -10, WALL + IW, OH + 10), BACK, DEPTH + 1)
    f = outer - cavity
    # 底の直上の凸（左右の壁から内へ。前から後ろまで通す：ブロックは前から入れる）
    for x0 in (WALL - 0.01, WALL + IW - BUMP_X):
        f = f + slab(box(x0, 0, x0 + BUMP_X + 0.01, BUMP_Y), BACK + SKIN + BUMP_ZGAP, DEPTH - SKIN - BUMP_ZGAP)   # 前後とも2.2mm空ける（ブロックの前後の厚さの間に隠れる）
    # 左右の壁のレール（上から下まで）。ブロックは上から差し込んで滑らせる
    for left in (True, False):
        f = f + along_y(rail_profile(left), 0, OH)
    # 連結：上端にも下端にも凸を出さず、左右の壁に穴だけをあける（両端が平らで「1」の区切りがはっきりする）。
    # 別に刷った角ピン（pin()）を2本差してつなぐ
    zl, zh = (DEPTH - PEG_T) / 2 - PEG_FIT, (DEPTH + PEG_T) / 2 + PEG_FIT
    for cx in (WALL / 2, OW - WALL / 2):
        x0, x1 = cx - PEG_W / 2 - PEG_FIT, cx + PEG_W / 2 + PEG_FIT
        f = f - slab(box(x0, -1, x1, PEG_L + PEG_FIT + 0.5), zl, zh)
        f = f - slab(box(x0, OH - PEG_L - PEG_FIT - 0.5, x1, OH + 1), zl, zh)
    # 目もり線（上端＝1）と文字。左の壁は立てて読む、右の壁は寝かせて（上を右に）読む
    tick = unary_union([box(0.8, OH - 0.6, WALL - 0.8, OH + 0.0)])
    tickL = box(1.0, FLOOR + IH - 0.5, WALL, FLOOR + IH + 0.5)
    tickR = box(OW - WALL, FLOOR + IH - 0.5, OW - 1.0, FLOOR + IH + 0.5)
    tL = text_poly(f'{k}L', 5.0)                                  # 立てて読む（そのまま）
    tL = affinity.translate(tL, WALL / 2, FLOOR + IH - 7)
    tR = affinity.rotate(text_poly(f'{k}m', 6.0), 0, origin=(0, 0))
    tR = affinity.rotate(tR, 90, origin=(0, 0))                   # 枠を右へ寝かせる（上が右）と正立する
    tR = affinity.translate(tR, OW - WALL / 2, FLOOR + IH - 12)
    marks = unary_union([tickL, tickR, tL, tR])
    return f - slab(marks, DEPTH - TXT_D, DEPTH + 1)


def pin():
    """連結の角ピン（幅5×厚さ6×長さ12）。平らな面を下にして刷る"""
    return chamfered_box(PEG_W, PEG_L * 2, PEG_T)


def to_tm(m):
    import trimesh
    me = m.to_mesh()
    return trimesh.Trimesh(np.array(me.vert_properties)[:, :3], np.array(me.tri_verts))


if __name__ == '__main__':
    import trimesh
    out = sys.argv[1]
    for k in (1, 2):
        t = to_tm(frame(k)); assert t.is_watertight
        t.export(f'{out}/masu_frame_{k}.stl')
        print('frame', k, (t.bounds[1] - t.bounds[0]).round(1), round(t.volume / 1000, 1), 'cm3')
    P = to_tm(pin()); assert P.is_watertight
    P.export(f'{out}/masu_pin.stl')
    trimesh.util.concatenate([to_tm(pin().translate((i * (PEG_W + 4), 0, 0))) for i in range(4)]).export(f'{out}/masu_pin_x4.stl')
    for n in (1, 2, 3, 4, 6, 8, 12):
        b, h, dh = block(n)
        ins = block_inlay(n)
        t = to_tm(b); assert t.is_watertight, n
        # 印刷用は正面を下にした向き。本体と文字は同じ座標なので、2つを一緒に読み込めば重なる
        b, ins = face_down(b), face_down(ins)
        to_tm(b).export(f'{out}/masu_block_1-{n}_body.stl')
        to_tm(ins).export(f'{out}/masu_block_1-{n}_text.stl')
        # 1組（n枚）を印刷台に並べる：縦に積んだ配置のまま 4mm ずつ離す
        cols = 1 if n <= 4 else 2
        parts = []
        for i in range(n):
            c, r = i % cols, i // cols
            parts.append((to_tm(b.translate((c * (IW + 4), r * (h + 4), 0))), to_tm(ins.translate((c * (IW + 4), r * (h + 4), 0)))))
        S = trimesh.util.concatenate([q[0] for q in parts])
        S.export(f'{out}/masu_set_1-{n}_body.stl')
        trimesh.util.concatenate([q[1] for q in parts]).export(f'{out}/masu_set_1-{n}_text.stl')
        print('1/%d' % n, 'h', round(h, 2), 'digit', round(dh, 1), 'set bbox', (S.bounds[1] - S.bounds[0]).round(0))
