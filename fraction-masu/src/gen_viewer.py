import sys, base64, json, re; sys.path.insert(0,'.')
import numpy as np, gen_masu as G
def mesh(m):
    me=m.to_mesh(); v=np.array(me.vert_properties)[:,:3].astype(np.float32); f=np.array(me.tri_verts).astype(np.uint32)
    return {'v':base64.b64encode(v.tobytes()).decode(),'f':base64.b64encode(f.tobytes()).decode()}
F1,F2=G.frame(1),G.frame(2); B={n:G.block(n) for n in (3,4,6)}
OH=G.IH+G.FLOOR; OW=G.IW+2*G.WALL; D=G.DEPTH
geo={'F1':mesh(F1),'F2':mesh(F2),'P':mesh(G.pin())}
for n,(b,h,_) in B.items(): geo['B%d'%n]=mesh(b); geo['T%d'%n]=mesh(G.block_inlay(n))
def place(n,i,ox=0,oy=0): b,h,_=B[n]; return [G.WALL+G.SIDE+ox, G.FLOOR+i*h+oy, G.BACK]
F=lambda k,p,**kw: dict(g=k,c='#2b2b2b',p=p,**kw)
R='#E07A5F'
jf={'c':[OW-G.WALL/2,OH,D/2],'h':40}
PZ=(D-G.PEG_T)/2
pins=lambda dy: [{'g':'P','c':'#f2c14e','p':[cx-G.PEG_W/2,OH-G.PEG_L+dy,PZ]} for cx in (G.WALL/2,OW-G.WALL/2)]; bf={'c':[G.WALL+5,6,D/2],'h':40}
sc={
 '5/6 L（かさ）':[F('F1',[0,0,0])]+[{'g':'B6','c':R,'p':place(6,i)} for i in range(5)],
 '1 − 1/3（消えた分を半透明）':[F('F1',[0,0,0])]+[{'g':'B3','c':R,'p':place(3,i)} for i in range(2)]+[{'g':'B3','c':'#dfe9ee','p':place(3,2),'t':0.35}],
 '1と2/3 L（2つ並べる）':[F('F1',[0,0,0]),F('F2',[90,0,0])]+[{'g':'B3','c':R,'p':place(3,i)} for i in range(3)]+[{'g':'B3','c':R,'p':place(3,i,90)} for i in range(2)],
 '5/4 m（寝かせてつなぐ）':[F('F1',[0,0,0],r=1),F('F2',[0,OH,0],r=1)]+[dict(x,r=1) for x in pins(0)]+[{'g':'B4','c':R,'p':place(4,i),'r':1} for i in range(4)]+[{'g':'B4','c':R,'p':place(4,0,0,OH),'r':1}],
 '底の凸と凹（分解）':{'focus':bf,'items':[F('F1',[0,0,0]),{'g':'B6','c':R,'p':place(6,0,0,10),'t':0.6}]},
 '底の凸と凹（はめた状態）':{'focus':bf,'items':[F('F1',[0,0,0]),{'g':'B6','c':R,'p':place(6,0)}]},
 '底の角を正面から（凸凹は隠れる）':{'focus':bf,'front':1,'items':[F('F1',[0,0,0])]+[{'g':'B6','c':R,'p':place(6,i)} for i in range(2)]},
 '枠の連結（分解）':{'focus':jf,'items':[F('F1',[0,0,0]),{'g':'F2','c':'#6b8fb3','p':[0,OH+26,0],'t':0.5}]+pins(13)},
 '枠の連結（はめた断面）':{'focus':jf,'clip':D/2,'items':[F('F1',[0,0,0]),{'g':'F2','c':'#6b8fb3','p':[0,OH,0]}]+pins(0)},
}
def addtext(items):
    out=[]
    for it in items:
        out.append(it)
        if it['g'].startswith('B'):
            t=dict(it); t['g']='T'+it['g'][1:]; t['c']='#ffffff'; out.append(t)
    return out
for k,v in sc.items():
    if isinstance(v,list): sc[k]=addtext(v)
    else: v['items']=addtext(v['items'])
p='masu-3d.html'; s=open(p,encoding='utf-8').read()
m=re.search(r'const GEO=(\{.*?\}), SC=(\{.*?\});\n',s,flags=re.S)
s=s[:m.start()]+'const GEO='+json.dumps(geo)+', SC='+json.dumps(sc,ensure_ascii=False)+';\n'+s[m.end():]
open(p,'w',encoding='utf-8').write(s)
