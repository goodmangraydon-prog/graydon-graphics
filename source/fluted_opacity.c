// Reeded glass: soft bodies of colour drifting behind a sheet of ribbed, frosted glass. The glass shows only where something is behind it.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
#define TAU 6.2831853f
typedef struct{float x,y,z;}V;static inline V v(float x,float y,float z){V a={x,y,z};return a;}static inline V add(V a,V b){return v(a.x+b.x,a.y+b.y,a.z+b.z);}static inline V mul(V a,float s){return v(a.x*s,a.y*s,a.z*s);}static inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}static inline V nrm(V a){return mul(a,1/sqrtf(dot(a,a)));}
static inline float cl(float x,float a,float b){return x<a?a:x>b?b:x;}static inline float ss(float a,float b,float x){x=cl((x-a)/(b-a),0,1);return x*x*(3-2*x);}static inline V mix(V a,V b,float t){return add(mul(a,1-t),mul(b,t));}
static inline float rnd(uint32_t*s){*s^=*s<<13;*s^=*s>>17;*s^=*s<<5;return (*s>>8)*(1.f/16777216.f);}
typedef struct{V c;float a,b,d,rot;V hi,lo;}B;
int main(int c,char**a){int W=atoi(a[1]),H=atoi(a[2]),S=atoi(a[3]);float T=atoi(a[4])/(float)atoi(a[5]),A=TAU*T;
  V PG=v(.980f,.976f,.961f);
  B o[4]={{v(-.92f+.50f*cosf(A),.02f+.20f*sinf(A),1.02f+.62f*sinf(A+.5f)),1.02f,.80f,.70f,.35f+.25f*sinf(A),v(.50f,.70f,.82f),v(.105f,.265f,.42f)},
          {v(.80f-.55f*cosf(A+.5f),-.10f-.26f*sinf(A),1.10f-.66f*sinf(A+.7f)),.90f,.70f,.62f,-.45f,v(.985f,.84f,.65f),v(.83f,.55f,.33f)},
          {v(.30f+.85f*sinf(A+1.2f),.36f*cosf(A+2.f),1.50f+.55f*cosf(A)),.62f,.50f,.50f,.8f,v(.93f,.93f,.90f),v(.56f,.68f,.76f)},
          {v(1.28f+.22f*sinf(A),.32f+.22f*cosf(A),.95f+.50f*sinf(A+3.2f)),.46f,.46f,.44f,0,v(.36f,.58f,.72f),v(.08f,.19f,.32f)}};
  V L=nrm(v(-.55f,.62f,-.56f));unsigned char*im=malloc(3*W*H);const float pt=.225f,ca=cosf(.16f),sa=sinf(.16f);
  #pragma omp parallel for schedule(dynamic,4)
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){uint32_t s=(x*73856093u)^(y*19349663u)^0x9e3779b9u;for(int k=0;k<5;k++)rnd(&s);float o1=rnd(&s),o2=rnd(&s),o3=rnd(&s),o4=rnd(&s);V sm=v(0,0,0);float cs=0;
    for(int q=0;q<S;q++){float r1=fmodf(o1+q*.7548777f,1),r2=fmodf(o2+q*.5698403f,1),r3=fmodf(o3+q*.8191725f,1),r4=fmodf(o4+q*.6710436f,1);float X=((x+r1)/W-.5f)*7.5f,Y=(.5f-(y+r2)/H)*7.5f*H/W-.12f;
      float U=ca*X+sa*Y;float f=U/pt;float sl=(f-floorf(f))*2-1;float g=.17f*sqrtf(-2*logf(r3*.9995f+.0003f)),t=TAU*r4;float bx=-sl*.52f/sqrtf(1.25f-sl*sl*.8f)*.9f;V d=v(bx*ca+g*cosf(t),bx*sa+g*sinf(t),1);d=nrm(d);V O=v(X,Y,0);
      float bt=1e9f;int hi=-1;V n;for(int k=0;k<4;k++){float cr=cosf(o[k].rot),sr=sinf(o[k].rot);V p=add(O,mul(o[k].c,-1));V pp=v((cr*p.x+sr*p.y)/o[k].a,(-sr*p.x+cr*p.y)/o[k].b,p.z/o[k].d),dd=v((cr*d.x+sr*d.y)/o[k].a,(-sr*d.x+cr*d.y)/o[k].b,d.z/o[k].d);float aa=dot(dd,dd),b=dot(pp,dd),cc=dot(pp,pp)-1,D=b*b-aa*cc;if(D<0)continue;float th=(-b-sqrtf(D))/aa;if(th<0){if(cc<0)th=0;else continue;}if(th<bt){bt=th;hi=k;V h=add(pp,mul(dd,th));V m=v(h.x/o[k].a,h.y/o[k].b,h.z/o[k].d);n=nrm(v(cr*m.x-sr*m.y,sr*m.x+cr*m.y,m.z));}}
      V col;if(hi>=0){float nl=dot(n,L);float w=ss(-.75f,.95f,nl);col=mix(o[hi].lo,o[hi].hi,w);float rim=powf(1-fabsf(n.z),2.5f);col=mix(col,hi==1?v(1,.90f,.78f):v(.72f,.83f,.88f),.35f*rim);V p=add(O,mul(d,bt));float air=ss(.2f,2.6f,p.z);col=mix(col,PG,.42f*air);}
      else{V p=add(O,mul(d,3.1f/d.z));float sh=0;for(int k=0;k<4;k++){float ex=(p.x-o[k].c.x-.55f)/(o[k].a*1.25f),ey=(p.y-o[k].c.y+.62f)/(o[k].b*1.25f);sh+=.16f*expf(-1.5f*(ex*ex+ey*ey));}sh=fminf(sh,.22f)*ss(3.3f,1.7f,fabsf(X))*ss(2.45f,1.3f,fabsf(Y+.1f));col=v(PG.x*(1-sh*.62f),PG.y*(1-sh*.80f),PG.z*(1-sh));}
      float cov=hi>=0?1:0;cs+=cov;float gl=1+cov*(.075f*sl-.05f*ss(.80f,1.0f,fabsf(sl)));col=mul(col,gl);sm=add(sm,v(fminf(col.x,.980f),fminf(col.y,.976f),fminf(col.z,.961f)));}
    sm=mul(sm,1.f/S);{float ex=((x+.5f)/W-.5f)*7.5f,ey=(.5f-(y+.5f)/H)*7.5f*H/W;float m=ss(3.72f,2.55f,fabsf(ex))*ss(2.62f,1.75f,fabsf(ey));cs*=m;}cs/=S;sm=v(cs,cs,cs);unsigned char*p=im+3*(y*W+x);p[0]=lroundf(sm.x*255);p[1]=lroundf(sm.y*255);p[2]=lroundf(sm.z*255);}
  FILE*fo=fopen(a[6],"wb");fprintf(fo,"P6 %d %d 255\n",W,H);fwrite(im,3,W*H,fo);fclose(fo);}
