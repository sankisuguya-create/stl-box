from tile import *
t=tile(); ax=P/2
def fold(m,deg):  # 隣のタイルを共有軸(x=P/2,z=0)回りに回す
    return m.translate([P,0,0]).translate([-ax,0,0]).rotate([0,-deg,0]).translate([ax,0,0])
for d in (0,45,90,-90,120):
    print('fold',d,'overlap mm3 =',round((t^fold(t,d)).volume(),3))
for r in (90,180,270):
    print('rot',r,'flat overlap =',round((t^t.rotate([0,0,r]).translate([P,0,0])).volume(),3))
# 角：床＋2壁
wa=fold(t,90); wb=fold(t,90).rotate([0,0,90])
print('wall-wall corner overlap =',round((wa^wb).volume(),3))
# ピンが相手の穴の中にあるか：ピンだけ取り出し相手の外形（穴なし）と比較
