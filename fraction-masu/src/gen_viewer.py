import sys, base64, json, re; sys.path.insert(0,'.')
import numpy as np, gen_masu as G
def mesh(m):
    me=m.to_mesh(); v=np.array(me.vert_properties)[:,:3].astype(np.float32); f=np.array(me.tri_verts).astype(np.uint32)
    return {'v':base64.b64encode(v.tobytes()).decode(),'f':base64.b64encode(f.tobytes()).decode()}
F1,F2=G.frame(1),G.frame(2); B={n:G.block(n) for n in (3,4,6)}
OH=G.IH+G.FLOOR; OW=G.IW+2*G.WALL; D=G.DEPTH
geo={'F1':mesh(F1),'F2':mesh(F2)}
for n,(b,h,_) in B.items(): geo['B%d'%n]=mesh(b); geo['T%d'%n]=mesh(G.block_inlay(n))
def place(n,i,ox=0,oy=0): b,h,_=B[n]; return [G.WALL+G.SIDE+ox, G.FLOOR+i*h+oy, G.BACK]
F=lambda k,p,**kw: dict(g=k,c='#2b2b2b',p=p,**kw)
R='#E07A5F'
bf={'c':[G.WALL+5,6,D/2],'h':40}
sc={
 '5/6 L（かさ）':[F('F1',[0,0,0])]+[{'g':'B6','c':R,'p':place(6,i)} for i in range(5)],
 '1 − 1/3（消えた分を半透明）':[F('F1',[0,0,0])]+[{'g':'B3','c':R,'p':place(3,i)} for i in range(2)]+[{'g':'B3','c':'#dfe9ee','p':place(3,2),'t':0.35}],
 '1と2/3 L（2つ並べる）':[F('F1',[0,0,0]),F('F2',[90,0,0])]+[{'g':'B3','c':R,'p':place(3,i)} for i in range(3)]+[{'g':'B3','c':R,'p':place(3,i,90)} for i in range(2)],
 '5/4 m（寝かせてつなぐ）':[F('F1',[0,0,0],r=1),F('F2',[0,OH,0],r=1)]+[{'g':'B4','c':R,'p':place(4,i),'r':1} for i in range(4)]+[{'g':'B4','c':R,'p':place(4,0,0,OH),'r':1}],
 '底の凸と凹（分解）':{'focus':bf,'items':[F('F1',[0,0,0]),{'g':'B6','c':R,'p':place(6,0,0,10),'t':0.6}]},
 '底の凸と凹（はめた状態）':{'focus':bf,'items':[F('F1',[0,0,0]),{'g':'B6','c':R,'p':place(6,0)}]},
 '底の角を正面から（凸凹は隠れる）':{'focus':bf,'front':1,'items':[F('F1',[0,0,0])]+[{'g':'B6','c':R,'p':place(6,i)} for i in range(2)]},
}

# ---- 収納ケース（ケースは z が上。表示は y が上なので (x, z, -y) に直す）
import gen_case as C
def mesh_xf(m, f):
    me=m.to_mesh(); vv=np.array(me.vert_properties)[:,:3]; vv=f(vv).astype(np.float32); ff=np.array(me.tri_verts).astype(np.uint32)
    if np.linalg.det(np.array([f(np.eye(3)[i:i+1])[0]-f(np.zeros((1,3)))[0] for i in range(3)]))<0: ff=ff[:,::-1].copy()
    return {'v':base64.b64encode(vv.tobytes()).decode(),'f':base64.b64encode(ff.tobytes()).decode()}
toView=lambda a: np.c_[a[:,0], a[:,2], -a[:,1]]
geo['CASE']=mesh_xf(C.case(), toView)
def frame_in_case(i):
    tx=C.WALL+i*(C.SLOT+C.RIB_T)+0.3; ty=C.WALL+C.CLR_W; tz=C.FLOOR
    return lambda a: toView(np.c_[a[:,2]+tx, a[:,1]+ty, a[:,0]+tz])
for i in range(C.N): geo['FC%d'%i]=mesh_xf(F1 if i%2==0 else F2, frame_in_case(i))
b6,h6,_=B[6]
for k in range(6):
    f=frame_in_case(2)
    geo['BC%d'%k]=mesh_xf(b6.translate((G.WALL+G.SIDE,k*h6,G.BACK)), f)
    geo['TC%d'%k]=mesh_xf(G.block_inlay(6).translate((G.WALL+G.SIDE,k*h6,G.BACK)), f)
sc['収納ケース（5枚）']={'above':1,'items':[{'g':'CASE','c':'#5b7c99','p':[0,0,0]}]+[{'g':'FC%d'%i,'c':'#2b2b2b','p':[0,0,0]} for i in range(C.N)]+[{'g':'BC%d'%k,'c':R,'p':[0,0,0]} for k in range(6)]+[{'g':'TC%d'%k,'c':'#ffffff','p':[0,0,0]} for k in range(6)]}

sc['収納ケース（空）']={'above':1,'items':[{'g':'CASE','c':'#5b7c99','p':[0,0,0]}]}
sc['収納ケース（底の押し上げ穴）']={'items':[{'g':'CASE','c':'#5b7c99','p':[0,0,0]}]}

def addtext(items):
    out=[]
    for it in items:
        out.append(it)
        if it['g'].startswith('B'):
            t=dict(it); t['g']='T'+it['g'][1:]; t['c']='#ffffff'; out.append(t)
    return out
for k,v in sc.items():
    if isinstance(v,list): sc[k]=addtext(v)
    elif not k.startswith('収納'): v['items']=addtext(v['items'])
p='masu-3d.html'; s=open(p,encoding='utf-8').read()
m=re.search(r'const GEO=(\{.*?\}), SC=(\{.*?\});\n',s,flags=re.S)
s=s[:m.start()]+'const GEO='+json.dumps(geo)+', SC='+json.dumps(sc,ensure_ascii=False)+';\n'+s[m.end():]
open(p,'w',encoding='utf-8').write(s)
