
import sys,glob,subprocess,os
import numpy as np, cv2
from PIL import Image
GS='/tmp/gs/node_modules/gifsicle/vendor/gifsicle'
PG=np.array([250,249,245],np.float32)
M=np.fromfile('/home/claude/gx/mask.bin',np.float32).reshape(128,128); M=np.tile(M,(3,4))[:320,:448]-.5
def DN(im,n): return cv2.bilateralFilter(im,5,14,2.2) if n=='t' else im
def enc(n,out,lossy):
    fr=[]
    yy,xx=np.mgrid[0:320,0:448]; m=np.clip(np.minimum(np.minimum(xx,447-xx),np.minimum(yy,319-yy))/16,0,1)[...,None].astype(np.float32)
    for f in sorted(glob.glob(f'fr/{n}/*.ppm')):
        a=cv2.resize(DN(cv2.imread(f),n)[:,:,::-1].astype(np.float32),(448,320),interpolation=cv2.INTER_AREA); fr.append(PG+(a-PG)*m)
    s=np.concatenate([f[::2,::2].reshape(-1,3) for f in fr[::4]]); D=np.abs(s-PG).max(1)
    lo=s[(D>1.2)&(D<34)]; hi=s[D>=34]
    def km(x,k):
        x=x[np.random.default_rng(1).permutation(len(x))[:60000]]; _,_,c=cv2.kmeans(x,k,None,(3,25,.2),1,cv2.KMEANS_PP_CENTERS); return c
    P=np.concatenate([PG[None],km(lo,62),km(hi,190)]); P=np.clip(np.rint(P),0,255)
    # lookup cube, 6 bits a channel would be too coarse for the shade, so search in blocks
    fs=[]; pal=P.astype(np.uint8).tobytes()+bytes(PG.astype(np.uint8))*(256-len(P))
    for f in fr:
        amp=np.clip(np.abs(f-PG).max(2)/3,0,1); g=f+(M*amp*3.4)[...,None]; x=g.reshape(-1,3); idx=np.zeros(len(x),np.uint8); far=np.where(np.abs(f-PG).max(2).ravel()>.7)[0]
        for i in range(0,len(far),20000):
            j=far[i:i+20000]; d=((x[j][:,None]-P[None])**2).sum(2); idx[j]=d.argmin(1)
        q=Image.frombytes('P',(448,320),idx.tobytes()); q.putpalette(pal); fs.append(q)
    fs[0].save('q/t.gif',save_all=True,append_images=fs[1:],duration=80,loop=0,transparency=0,disposal=2,optimize=False)
    subprocess.run([GS,'-O3',f'--lossy={lossy}','--loopcount=forever','q/t.gif','-o',out],check=True)
    print(n,Image.open(out).n_frames,f'{os.path.getsize(out)/1e6:.2f} MB',flush=True)
for a in sys.argv[1:]:
    n,o,l=a.split(':'); enc(n,'gif/'+o,int(l))
