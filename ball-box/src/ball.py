import math,struct
def save(name,tris):
    with open(name,'wb') as f:
        f.write(b'\0'*80);f.write(struct.pack('<I',len(tris)))
        for a,b,c in tris:
            u=[b[i]-a[i] for i in range(3)];v=[c[i]-a[i] for i in range(3)]
            n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];l=math.sqrt(sum(x*x for x in n)) or 1
            f.write(struct.pack('<12fH',*[x/l for x in n],*a,*b,*c,0))
def box(x0,y0,z0,x1,y1,z1):
    p=[(x,y,z) for x in(x0,x1) for y in(y0,y1) for z in(z0,z1)]
    F=[(0,1,3,2),(4,6,7,5),(0,4,5,1),(2,3,7,6),(0,2,6,4),(1,5,7,3)]
    t=[]
    for a,b,c,d in F:t+=[(p[a],p[b],p[c]),(p[a],p[c],p[d])]
    return t
def sphere(r,n=96,half=False):
    t=[];m=n//2;i0=m//2 if half else 0
    P=lambda i,j:(r*math.sin(math.pi*i/m)*math.cos(2*math.pi*j/n),r*math.sin(math.pi*i/m)*math.sin(2*math.pi*j/n),r*math.cos(math.pi*i/m)+(0 if half else r))
    for i in range(i0,m):
        for j in range(n):
            a,b,c,d=P(i,j),P(i+1,j),P(i+1,j+1),P(i,j+1)
            if i>0:t.append((a,b,d))
            if i<m-1:t.append((b,c,d))
    if half:
        for j in range(n):t.append(((0,0,0),P(i0,j+1),P(i0,j)))
        t=[tuple((x,y,-z) for x,y,z in tr)[::-1] for tr in t]  # flat face down
    return t
save('ball_6cm.stl',sphere(30))
save('ball_6cm_half.stl',sphere(30,half=True))
