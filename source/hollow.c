// Strata: the page itself opens and drops away in soft terraces. Path-traced. strata W H spp frame n out.ppm
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
#define TAU 6.2831853f
typedef struct{float x,y,z;}V;static inline V v(float x,float y,float z){V a={x,y,z};return a;}static inline V add(V a,V b){return v(a.x+b.x,a.y+b.y,a.z+b.z);}static inline V sub(V a,V b){return v(a.x-b.x,a.y-b.y,a.z-b.z);}static inline V mul(V a,float s){return v(a.x*s,a.y*s,a.z*s);}static inline V had(V a,V b){return v(a.x*b.x,a.y*b.y,a.z*b.z);}
static inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}static inline V nrm(V a){return mul(a,1/sqrtf(dot(a,a)));}static inline V cross(V a,V b){return v(a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x);}
static inline float cl(float x,float a,float b){return x<a?a:x>b?b:x;}static inline float ss(float a,float b,float x){x=cl((x-a)/(b-a),0,1);return x*x*(3-2*x);}static inline V mix(V a,V b,float t){return add(mul(a,1-t),mul(b,t));}
#define NX 1500
#define NY 1000
#define PU 220.f
static float Hh[NX*NY],T,zmin;
static float fld(float x,float y){float a=TAU*T;float X=x+.16f*sinf(1.4f*y+a)+.10f*sinf(2.3f*y-x-a),Y=y+.14f*sinf(1.3f*x-a+.7f);
  float r=sqrtf(X*X/(2.65f*2.65f)+Y*Y/(1.75f*1.75f));float w=1-ss(.25f,1.0f,r);
  float f=.50f+.30f*sinf(1.25f*X+.55f*Y-a*0+.5f*sinf(a))+.26f*sinf(-.9f*X+1.75f*Y+.7f*cosf(a)+.8f)+.16f*sinf(2.3f*X-1.2f*Y+a+2)+.07f*sinf(3.6f*X+2.9f*Y-a);return w*cl(f*1.35f,0,1.5f);}
static inline float ht(float x,float y){float a=x*PU+NX/2,b=y*PU+NY/2;if(a<0||b<0||a>=NX-1||b>=NY-1)return 0;int i=a,j=b;a-=i;b-=j;const float*p=Hh+j*NX+i;return (p[0]*(1-a)+p[1]*a)*(1-b)+(p[NX]*(1-a)+p[NX+1]*a)*b;}
static inline V nor(float x,float y){float e=1.3f/PU;return nrm(v(ht(x-e,y)-ht(x+e,y),ht(x,y-e)-ht(x,y+e),2*e));}
static int hit(V o,V d,V*h){float t=0;if(o.z>0){if(d.z>=0)return 0;t=-o.z/d.z;}float hz=sqrtf(d.x*d.x+d.y*d.y);float pt=t;for(int k=0;k<700;k++){V p=add(o,mul(d,t));if(p.z>.0005f&&d.z>0)return 0;float g=p.z-ht(p.x,p.y);if(g<0){float a=pt,b=t;for(int q=0;q<7;q++){float m=.5f*(a+b);V r=add(o,mul(d,m));if(r.z<ht(r.x,r.y))b=m;else a=m;}*h=add(o,mul(d,a));return 1;}pt=t;t+=fmaxf(.006f,g*.42f);if(t>40)return 0;}return 0;}
static inline float rnd(uint32_t*s){*s^=*s<<13;*s^=*s>>17;*s^=*s<<5;return (*s>>8)*(1.f/16777216.f);}
static V alb(float z){float d=-z/1.45f;V P=v(.980f,.976f,.961f);V c=mix(P,v(.94f,.885f,.815f),ss(.06f,.20f,d));c=mix(c,v(.875f,.725f,.585f),ss(.20f,.40f,d));c=mix(c,v(.70f,.72f,.70f),ss(.40f,.50f,d));c=mix(c,v(.33f,.55f,.68f),ss(.48f,.64f,d));return mix(c,v(.12f,.28f,.43f),ss(.64f,1.0f,d));}
int main(int c,char**a){int W=atoi(a[1]),H=atoi(a[2]),S=atoi(a[3]);T=atoi(a[4])/(float)atoi(a[5]);
  #pragma omp parallel for
  for(int j=0;j<NY;j++)for(int i=0;i<NX;i++){float f=fld((i-NX/2)/PU,(j-NY/2)/PU);float N=8;float q=f*N/1.5f*1.35f;float k=floorf(q),r=q-k;float st=k+ss(.0f,1.f,(r-.5f)/.62f+.5f);st=.78f*st+.22f*q;float z=-st*(1.45f/N)*.86f;Hh[j*NX+i]=f<=0?0:z*ss(0,.10f,f);}
  float el=1.02f;V C=v(0,-16*cosf(el),16*sinf(el)),tg=v(0,.0f,-.25f),f=nrm(sub(tg,C)),rt=nrm(cross(f,v(0,0,1))),u=cross(rt,f);float hw=3.2f/16;V L=nrm(v(-.55f,.38f,.74f));V l1=nrm(cross(L,v(0,0,1))),l2=cross(L,l1);float SUN=.50f/L.z,SKY=.50f;unsigned char*im=malloc(3*W*H);
  #pragma omp parallel for schedule(dynamic,2)
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){uint32_t s=(x*73856093u)^(y*19349663u)^0x9e3779b9u;for(int k=0;k<4;k++)rnd(&s);float o[6];for(int k=0;k<6;k++)o[k]=rnd(&s);static const float g[6]={.7548777f,.5698403f,.8191725f,.6710436f,.5497005f,.8566749f};V sm=v(0,0,0);V sat=v(0,0,0);(void)sat;
    for(int q=0;q<S;q++){float r[6];for(int k=0;k<6;k++)r[k]=fmodf(o[k]+q*g[k],1);float px=((x+r[0])/W*2-1)*hw,py=(1-(y+r[1])/H*2)*hw*H/W;V d=nrm(add(f,add(mul(rt,px),mul(u,py))));V O=C,th=v(1,1,1),ac=v(0,0,0);
      for(int b=0;b<4;b++){V h;if(!hit(O,d,&h)){ac=add(ac,had(th,v(SKY*.985f,SKY*1.0f,SKY*1.02f)));break;}V n=nor(h.x,h.y);th=had(th,alb(h.z));V p=add(h,mul(n,.004f));float rr=.24f*sqrtf(r[2]),t=TAU*r[3];V ld=nrm(add(L,add(mul(l1,rr*cosf(t)),mul(l2,rr*sinf(t)))));float nl=dot(n,L);V h2;if(nl>0&&!hit(p,ld,&h2))ac=add(ac,mul(th,SUN*nl));
        float cz=sqrtf(1-r[4]),sz=sqrtf(r[4]),ph=TAU*r[5];V t1=nrm(cross(n,fabsf(n.x)<.7f?v(1,0,0):v(0,1,0))),t2=cross(n,t1);d=add(mul(n,cz),add(mul(t1,sz*cosf(ph)),mul(t2,sz*sinf(ph))));O=p;for(int k=2;k<6;k++)r[k]=fmodf(r[k]+.618f+.1f*k,1);}
      {float l=(ac.x+ac.y+ac.z)/3;ac=mix(v(l,l,l),ac,.84f);sm=add(sm,v(fminf(ac.x,1.02f),fminf(ac.y,1.02f),fminf(ac.z,1.02f)));}}
    sm=mul(sm,1.f/S);float lm=(sm.x+sm.y+sm.z)/3/.972f;float gg=lm<1?powf(cl(lm,.02f,1),-.36f):1;sm=mul(sm,gg);sm=had(sm,v(1.0079f,1.0010f,.98948f));{float e=cl(1-lm,0,1);sm=had(sm,v(1+.10f*e,1+.02f*e,1-.07f*e));}unsigned char*p=im+3*(y*W+x);p[0]=lroundf(cl(sm.x,0,.9804f)*255);p[1]=lroundf(cl(sm.y,0,.9765f)*255);p[2]=lroundf(cl(sm.z,0,.9608f)*255);}
  FILE*o=fopen(a[6],"wb");fprintf(o,"P6 %d %d 255\n",W,H);fwrite(im,3,W*H,o);fclose(o);}
