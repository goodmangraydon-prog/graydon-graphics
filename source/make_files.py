import numpy as np,cv2,glob,os,subprocess
from PIL import Image
PG=np.array([250,249,245],np.float32)
N={'r':'3-fluted','c':'5-cloud','t':'6-hollow'}
def rd(f): return cv2.imread(f)[:,:,::-1].astype(np.float32)
def border(h,w,b):
    yy,xx=np.mgrid[0:h,0:w].astype(np.float32); m=np.clip(np.minimum(np.minimum(xx,w-1-xx),np.minimum(yy,h-1-yy))/b,0,1); return m
def rgba(c,cov,k):
    if k=='t': c=cv2.bilateralFilter(c.astype(np.uint8),5,14,2.2).astype(np.float32)
    h,w=c.shape[:2]; d=c-PG; d[np.abs(d).max(2)<1.2]=0
    d*=border(h,w,w*16/448)[...,None]; c=PG+d
    amin=np.clip((-d/PG).max(2),0,1)              # least opacity that can still give this colour
    amin=np.maximum(amin,np.clip((d/(255-PG+1e-3)).max(2),0,1)*0)
    A=np.maximum(amin,cov*(1 if k!='t' else .96)); A=np.where(A<.004,0,A)
    rgb=np.where(A[...,None]>0,(c-PG*(1-A[...,None]))/np.maximum(A[...,None],1e-3),PG); 
    return np.dstack([np.clip(rgb,0,255),A*255]).round().astype(np.uint8)
for k,n in N.items():
    s=rgba(rd(f'big/{k}/000.ppm'),rd(f'big/{k}/cov.ppm')[...,0]/255,k); Image.fromarray(s,'RGBA').save(f'ship/{n}.png',optimize=True)
    fr=[]
    for f in sorted(glob.glob(f'fr/{k}/*.ppm')):
        C=rd(f); CV=rd(f'cov/{k}/'+os.path.basename(f))[...,0]
        if k=='r': C=cv2.bilateralFilter(C.astype(np.uint8),7,16,2.6).astype(np.float32); CV=cv2.GaussianBlur(CV,(0,0),1.1)
        a=rgba(C,CV/255,k).astype(np.float32); al=a[...,3:]/255; p=np.dstack([a[...,:3]*al,al]); p=cv2.resize(p,(700,500),interpolation=cv2.INTER_AREA); al=p[...,3:]; o=np.dstack([p[...,:3]/np.maximum(al,1e-4),al*255]).clip(0,255).round().astype(np.uint8); o[o[...,3]==0]=0; fr.append(Image.fromarray(o,'RGBA'))
    fr[0].save(f'ship/{n}.webp',save_all=True,append_images=fr[1:],duration=80,loop=0,quality=76 if k=='r' else 82,alpha_quality=100,method=4,background=(0,0,0,0))
    g={'r':'Fluted','c':'Cloud','t':'Hollow'}[k]; subprocess.run(['cp',f'gif/{g}.gif',f'ship/{n}.gif'])
# tiles: two inks close to the fill, seamless
def noise(n,seed,fs):
    r=np.random.default_rng(seed); yy,xx=np.mgrid[0:n,0:n]/n*2*np.pi; z=np.zeros((n,n))
    for (i,j) in fs: z+=np.cos(i*xx+j*yy+r.uniform(0,6.28))*r.uniform(.6,1)/np.hypot(i,j)**.7
    return z/np.abs(z).max()
def tile(n,m,name):
    for t,b,i in (('warm',(0xd8,0xaf,0x84),(0xe3,0x9d,0x5a)),('sea',(0x3d,0x70,0x94),(0x2f,0x5c,0x7c))):
        q=np.array(b)+(np.array(i)-np.array(b))*m[...,None]; Image.fromarray(q.round().astype(np.uint8)).save(f'ship/{name}-{t}.png',optimize=True)
yy,xx=np.mgrid[0:32,0:32]; u=((xx*2-yy*0+yy*.5*2*0)+0)/32.; u=((xx*2+(-yy))/32.)%1
tile(32,np.clip(u**2.2,0,1)*(1-np.clip((u-.92)/.08,0,1)*.9),'3-fluted')
z=noise(96,4,[(1,0),(0,1),(1,1),(2,1),(1,-2),(3,1),(2,-3),(4,2),(3,-4),(5,1)]); s=lambda a,b,x:(lambda t:t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1))
# overlapping soft scallops: each puff is dark at its rim and clears toward its middle
Y,X=np.mgrid[0:96,0:96].astype(float); m=np.zeros((96,96)); done=np.zeros((96,96),bool)
for row in range(7,-3,-1):
    cy=row*24+18; cx=0 if row%2 else 24
    dx=np.minimum(np.abs(X-cx)%48,48-np.abs(X-cx)%48); dy=Y-cy; d=np.hypot(dx,dy)/27.
    put=(d<1)&~done; m[put]=(np.clip((d-.45)/.55,0,1)**2.2)[put]; done|=put
tile(96,m,'5-cloud')
z=noise(96,11,[(1,0),(0,1),(1,1),(1,-1),(2,1)]); v=(z*3.2)%1; tile(96,1-s(.10,.24,np.minimum(v,1-v)),'6-hollow')
o=Image.new('RGB',(1500,1500),(250,249,245))
for r,n in enumerate(N.values()):
    p=Image.open(f'ship/{n}.png');im=Image.open(f'ship/{n}.webp')
    for c,(bg,src) in enumerate((((250,249,245),p),((61,112,148),p),((42,37,32),im))):
        if src is im: im.seek(30)
        a=src.convert('RGBA').resize((500,357),Image.LANCZOS);b=Image.new('RGBA',a.size,bg+(255,));b.alpha_composite(a);o.paste(b.convert('RGB'),(c*500,r*400))
    for c,t in enumerate(('warm','sea')):
        ti=Image.open(f'ship/{n}-{t}.png');
        for x in range(0,480,ti.width): 
            for y in range(0,96,ti.height): o.paste(ti,(c*500+x,1210+r*98+y))
o.save('ship/look.jpg',quality=92)
for f in sorted(os.listdir('ship')): print(f,os.path.getsize('ship/'+f))
