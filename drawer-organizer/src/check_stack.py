"""書き出したSTLを輪切りにして、トレーとふたが重なるかを確かめる。
使い方: python3 check_stack.py [STLのフォルダー]   必要: trimesh shapely networkx scipy
寸法を変えてSTLを書き出し直したら、登録する前に必ず実行する。1か所でもぶつかれば終了コード1。"""
import sys
from pathlib import Path
import numpy as np
import trimesh
from shapely.affinity import affine_transform
from shapely.ops import unary_union

NEST = 3.0     # 上のトレーが沈む深さ
LID_FOOT = 5.4 # ふたの天面から、沈む段の下端まで
D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "stl"
TRAYS = ["tray1_check", "tray2_pens", "tray3_small-parts", "tray4_large-supplies"]


def cut(m, z):
    s = m.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
    if s is None:
        return None
    p, T = s.to_2D()
    return affine_transform(unary_union(p.polygons_full), [T[0, 0], T[0, 1], T[1, 0], T[1, 1], T[0, 3], T[1, 3]])


def test(lo, up, z0):
    """upの沈む段の下端がz=0。z0からNESTまでの各高さで、重なる面積の最大と、横の隙間の最小を返す。"""
    top, area, gap = lo.bounds[1][2], 0.0, 99.0
    for z in np.arange(z0 + 0.05, NEST, 0.1):
        a, b = cut(lo, top - NEST + z), cut(up, z)
        if a is None or b is None:
            continue
        area, gap = max(area, a.intersection(b).area), min(gap, a.distance(b))
    return area, gap


M = {n: trimesh.load(D / f"{n}.stl") for n in TRAYS}
lid = trimesh.load(D / "lid.stl")  # 印刷の向き（天面が下）なので裏返す
lid.apply_transform(np.diag([-1.0, 1, -1, 1]))
lid.apply_translation([0, 0, LID_FOOT - lid.bounds[1][2]])
bad = 0
for lo, up, m, z0 in [(a, b, M[b], 0.0) for a in TRAYS for b in TRAYS if a != b] + [("tray1_check", "lid", lid, lid.bounds[0][2])]:
    area, gap = test(M[lo], m, z0)
    ok = area < 0.01
    bad += not ok
    print("OK " if ok else "NG ", f"{lo} の上に {up}: 重なり {area:.2f}mm2 / 横の隙間 {gap:.2f}mm")
# 引き出しの中：天面を下にして底に置いたふた（STLの向きのまま、左右の位置は①と同じ）の段の上に、①が載る
stored = trimesh.load(D / "lid.stl")
area, gap = 0.0, 99.0
for z in np.arange(LID_FOOT + 0.05, stored.bounds[1][2], 0.1):
    a, b = cut(stored, z), cut(M["tray1_check"], z - LID_FOOT)
    if a is not None and b is not None:
        area, gap = max(area, a.intersection(b).area), min(gap, a.distance(b))
ok = area < 0.01
bad += not ok
print("OK " if ok else "NG ", f"しまったふたの上に tray1_check: 重なり {area:.2f}mm2 / 出っ張りの隙間 {gap:.2f}mm")
print("すべて重なる" if not bad else f"{bad} 組がぶつかる")
sys.exit(1 if bad else 0)
