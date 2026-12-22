// Cloud: a volume of mist lit from one side. cloud W H frame n out.ppm
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#define TAU 6.2831853f
#define NX 300
#define NY 150
#define NZ 130
#define I(i,j,k) ((i)+NX*((j)+NY*(k)))
static float D[NX*NY*NZ],S1[NX*NY*NZ],S2[NX*NY*NZ],T;
static inline float cl(float x,float a,float b){return x<a?a:x>b?b:x;}static inline float ss(float a,float b,float x){x=cl((x-a)/(b-a),0,1);return x*x*(3-2*x);}
static inline unsigned h4(int x,int y,int z,int w){unsigned h=x*374761393u+y*668265263u+z*2147483647u*3u+w*1274126177u;h=(h^(h>>13))*1274126177u;return h^(h>>16);}
static inline float gr(unsigned h,float x,float y,float z,float w){float a=(h&1)?x:-x,b=(h&2)?y:-y,c=(h&4)?z:-z,d=(h&8)?w:-w;int k=(h>>4)&3;return k==0?b+c+d:k==1?a+c+d:k==2?a+b+d:a+b+c;}
static float n4(float x,float y,float z,float w,int pw){int i=floorf(x),j=floorf(y),k=floorf(z),l=floorf(w);float fx=x-i,fy=y-j,fz=z-k,fw=w-l;
#define F(t) (t*t*t*(t*(t*6-15)+10))
 float u=F(fx),v=F(fy),s=F(fz),r=F(fw),o=0;for(int c=0;c<16;c++){int a=c&1,b=(c>>1)&1,d=(c>>2)&1,e=c>>3;float g=(a?u:1-u)*(b?v:1-v)*(d?s:1-s)*(e?r:1-r);o+=g*gr(h4(i+a,j+b,k+d,((l+e)%pw+pw)%pw),fx-a,fy-b,fz-d,fw-e);}return o;}
static inline float tri(const float*f,float x,float y,float z){if(x<0||y<0||z<0||x>=NX-1||y>=NY-1||z>=NZ-1)return 0;int i=x,j=y,k=z;float fx=x-i,fy=y-j,fz=z-k;const float*c=f+I(i,j,k),*d=c+NX*NY;return ((c[0]*(1-fx)+c[1]*fx)*(1-fy)+(c[NX]*(1-fx)+c[NX+1]*fx)*fy)*(1-fz)+((d[0]*(1-fx)+d[1]*fx)*(1-fy)+(d[NX]*(1-fx)+d[NX+1]*fx)*fy)*fz;}
#define VX (5.6f/NX)
static void light(float*S,float lx,float ly,float lz){float st=2.2f;
  #pragma omp parallel for collapse(2) schedule(dynamic,8)
  for(int k=0;k<NZ;k++)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float o=0;for(int s=1;s<44;s++){float t=s*st*(1+s*.012f);float x=i+lx*t,y=j+ly*t,z=k+lz*t;if(x<0||y<0||z<0||x>=NX-1||y>=NY-1||z>=NZ-1)break;o+=tri(D,x,y,z)*st*(1+s*.024f);}S[I(i,j,k)]=o*VX;}}
int main(int c,char**a){int W=atoi(a[1]),H=atoi(a[2]);T=atoi(a[3])/(float)atoi(a[4]);float A=TAU*T;
  float bx[9]={-1.75,-1.05,-.35,.35,1.0,1.65,-.7,.15,.75},bz[9]={.62,.86,1.02,1.18,.92,.66,.60,.66,.60},br[9]={.50,.66,.74,.80,.66,.46,.72,.80,.70},by[9]={.05,.12,.18,.05,.1,-.05,-.36,-.42,-.34};
  #pragma omp parallel for collapse(2) schedule(dynamic,4)
  for(int k=0;k<NZ;k++)for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float x=(i-NX*.5f)*VX,y=(j-NY*.5f)*VX,z=k*VX+.10f;float s=0;for(int m=0;m<9;m++){float w=.06f*sinf(A+m*2.1f);float dx=(x-bx[m]-w)/1.12f,dy=y-by[m],dz=(z-bz[m]-w*.7f)*(z<bz[m]?1.45f:1);float d=1-sqrtf(dx*dx+dy*dy+dz*dz)/br[m];s=fmaxf(s,-9);s+=d>-.6f?expf(5*d)*.02f:0;}
    float base=s>1e-5f?logf(s/.02f+1e-4f)/5:-1;if(base<-.42f){D[I(i,j,k)]=0;continue;}
    float f=0,am=.5f,q=1.55f;int pw=1;for(int o=0;o<5;o++){int pp=o<2?2:o+1;float n=n4(x*q+o*7.3f,y*q+3.1f*o,z*q-o*1.7f,T*pp+o*.37f,pp);f+=am*(1-fabsf(n)*1.75f);am*=.52f;q*=2.07f;pw+=1;}
    float d=base+(f-.50f)*1.25f+.02f;d*=1;D[I(i,j,k)]=ss(0,.16f,d)*(.35f+.65f*ss(0,.5f,d));}
  light(S1,-.58f,-.16f,.80f);light(S2,.86f,-.34f,-.10f);
  float el=.17f,ce=cosf(el),se=sinf(el);unsigned char*im=malloc(3*W*H);
  #pragma omp parallel for schedule(dynamic,4)
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){float X=((x+.5f)/W-.5f)*6.1f,Z=(.5f-(y+.5f)/H)*6.1f*H/W;float C[3]={0,0,0},tr=1;float jt=((x*13+y*7)%16)/16.f;
    for(int s=0;s<230&&tr>.01f;s++){float t=-1.9f+(s+jt)*.0165f;float yy=t*ce+Z*se,zz=1.02f+Z*ce-t*se;float gx=X/VX+NX*.5f,gy=yy/VX+NY*.5f,gz=(zz-.10f)/VX;float d=tri(D,gx,gy,gz);if(d<.002f)continue;float a1=1-expf(-d*15.f*.0165f);
      float l1=tri(S1,gx,gy,gz),l2=tri(S2,gx,gy,gz);float key=.72f*expf(-3.6f*l1)+.28f*expf(-.8f*l1);float warm=.7f*expf(-3.8f*l2)+.3f*expf(-1.0f*l2);float h=ss(.2f,1.7f,zz);float pow=1-.35f*expf(-d*3);
      float R=.27f+.13f*h,G=.45f+.12f*h,B=.61f+.10f*h;float kk=cl(key*1.35f*pow,0,1);R+=(.985f-R)*kk;G+=(.975f-G)*kk;B+=(.955f-B)*kk;float ww=cl(warm*.95f,0,1)*(1-kk*.75f)*ss(-1.2f,1.6f,X);R+=(.93f-R)*ww;G+=(.715f-G)*ww;B+=(.52f-B)*ww;C[0]+=tr*a1*R;C[1]+=tr*a1*G;C[2]+=tr*a1*B;tr*=1-a1;}
    float P[3]={.980f,.976f,.961f};float g=0;float gx=X-.42f,gz=(Z+1.42f);{ // shade below
      float q=exp(-gx*gx/3.2f-gz*gz/.055f);g=.13f*q*ss(3.0f,2.0f,fabsf(X));}
    for(int k=0;k<3;k++){float sc[3]={.62f,.80f,1.0f};float v=C[k]+tr*P[k]*(1-g*sc[k]);im[3*(y*W+x)+k]=lroundf(cl(v,0,P[k])*255);}}
  FILE*o=fopen(a[5],"wb");fprintf(o,"P6 %d %d 255\n",W,H);fwrite(im,3,W*H,o);fclose(o);}
