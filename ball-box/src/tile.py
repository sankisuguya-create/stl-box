# 蝶番スナップ式タイル（床・壁共通）。寸法mm。試し刷り後はここの数値だけ調整する
import numpy as np
from manifold3d import Manifold
import trimesh
P=63.0   # タイルの間隔（つないだ時の軸間距離）
T=5.0    # 板厚
R=3.0    # 筒の半径（板厚方向は T で切り落とす）
C=0.4    # 回転すき間（相手の筒と本体の間）
G=0.4    # 筒どうしの軸方向すき間
PIN_R,PIN_TIP,PIN_H=1.5,0.7,0.9   # ピン（円すい台）
HOLE_ADD=0.2  # 穴の半径の余裕
SEG=48

def cyl_y(h,r1,r2,y0):  # y方向の円すい台、y0から+yへ
    return Manifold.cylinder(h,r1,r2,SEG).rotate([-90,0,0]).translate([0,y0,0])

def edge():
    m=R+C+0.5; L=P-2*m; w=L/4; s0=-L/2; ax=P/2
    add=[];sub=[]
    for k in (0,2):
        a,b=s0+k*w+G/2, s0+(k+1)*w-G/2
        kn=cyl_y(b-a,R,R,a)+Manifold.cube([R+C+1,b-a,T]).translate([-(R+C+1),a,-T/2])
        add.append(kn.translate([ax,0,0]))
        if k==0: add.append(cyl_y(PIN_H,PIN_R,PIN_TIP,b).translate([ax,0,0]))
        else:
            for face,d in ((a,1),(b,-1)):
                h=PIN_H+0.3
                cone=cyl_y(h,PIN_R+HOLE_ADD,PIN_TIP+HOLE_ADD,0)
                if d<0: cone=cone.rotate([0,0,180])
                sub.append(cone.translate([ax,face if d>0 else face,0]))
    return add,sub

def tile():
    hb=P/2-(R+C)
    body=Manifold.cube([2*hb,2*hb,T]).translate([-hb,-hb,-T/2])
    add,sub=edge(); A=[];S=[]
    for r in (0,90,180,270):
        A+=[x.rotate([0,0,r]) for x in add]; S+=[x.rotate([0,0,r]) for x in sub]
    t=body
    for x in A: t=t+x
    slab=Manifold.cube([P+20,P+20,T]).translate([-(P+20)/2,-(P+20)/2,-T/2])
    t=t^slab
    for x in S: t=t-x
    return t

def to_tm(m):
    g=m.to_mesh(); return trimesh.Trimesh(np.array(g.vert_properties)[:,:3],np.array(g.tri_verts))

if __name__=='__main__':
    t=to_tm(tile()); t.apply_translation([0,0,T/2])
    print('watertight',t.is_watertight,'extent',t.extents.round(1))
    t.export('tile.stl')
