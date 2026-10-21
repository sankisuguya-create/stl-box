import numpy as np,matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from manifold3d import Manifold
import tile as M
t=M.tile(); P=M.P
up=t.translate([P/2,0,0]).rotate([0,-90,0]).translate([P/2,0,0])  # +x辺に立てた壁（床タイル中心基準）
if up.bounding_box()[5]<20: up=t.translate([P/2,0,0]).rotate([0,90,0]).translate([P/2,0,0])
NX,NY=4,2
floor=[t.translate([i*P,j*P,0]) for i in range(NX) for j in range(NY)]
walls=[]
for i in range(NX):
    walls.append(up.rotate([0,0,90]).translate([i*P,(NY-1)*P,0]))
    walls.append(up.rotate([0,0,-90]).translate([i*P,0,0]))
for j in range(NY):
    walls.append(up.translate([(NX-1)*P,j*P,0]))
    walls.append(up.rotate([0,0,180]).translate([0,j*P,0]))
bz=M.T/2+30
x0=-P/2+M.T/2+30.2; y0=-P/2+M.T/2+30.2
balls=[Manifold.sphere(30,48).translate([x0+i*60.2,y0+j*60.2,bz]) for i in range(NX) for j in range(NY)]
# 干渉チェック
allp=floor+walls; tot=0
for a in range(len(allp)):
    for b in range(a+1,len(allp)): tot+=(allp[a]^allp[b]).volume()
bt=sum((b^p).volume() for b in balls for p in allp)
print('tile-tile overlap',round(tot,2),'ball-tile overlap',round(bt,2))
def polys(m):
    g=m.to_mesh(); v=np.array(g.vert_properties)[:,:3]; return v[np.array(g.tri_verts)]
def draw(ax,ms,fc,a,ec='none'):
    for m in ms: ax.add_collection3d(Poly3DCollection(polys(m),fc=fc,alpha=a,ec=ec,lw=.1))
f=plt.figure(figsize=(15,7))
ax=f.add_subplot(121,projection='3d')
draw(ax,floor,'#7fb0e0',.9); draw(ax,walls,'#a9d0f2',.25); draw(ax,balls,'#f0a030',1)
ax.set_xlim(-40,240);ax.set_ylim(-80,200);ax.set_zlim(-5,130);ax.set_box_aspect((1,1,.48))
ax.view_init(50,-60);ax.set_axis_off();ax.set_title('Floor 4x2 + walls 12 = 20 tiles, 8 balls',fontsize=13)
ax=f.add_subplot(122,projection='3d')
draw(ax,[t],'#7fb0e0',1,'#234'); draw(ax,[up],'#f09090',1,'#422')
ax.set_xlim(-40,80);ax.set_ylim(-60,60);ax.set_zlim(-5,70);ax.set_box_aspect((1,1,.6))
ax.view_init(30,-35);ax.set_axis_off();ax.set_title('2 tiles: same part, hinge folded 90 deg',fontsize=13)
plt.tight_layout();plt.savefig('preview.png',dpi=110)
