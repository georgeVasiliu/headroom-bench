#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int adj[NV][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

int K;
int *sp; unsigned char *sin_; short *spn; int *slen, *sB;
int *np; unsigned char *nin; short *npn; int *nlen, *nB;
int *cpar, *cw, *cB, *cpre;
int cnt[NV+2];

unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

int bestlen=0, bestpath[NV];

int main(int argc,char**argv){
  K = argc>1?atoi(argv[1]):5000;
  double tlim = argc>2?atof(argv[2]):30.0;
  rs ^= (unsigned long long)time(NULL)*2654435761u;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), i=0;
    adj[v][i++]=vid((x+1)%NX,y,z);
    adj[v][i++]=vid((x+NX-1)%NX,y,z);
    adj[v][i++]=vid(x,(y+1)%NY,z);
    adj[v][i++]=vid(x,(y+NY-1)%NY,z);
    adj[v][i++]=vid(x,y,(z+1)%NZ);
    adj[v][i++]=vid(x,y,(z+NZ-1)%NZ);
  }
  sp=malloc((size_t)K*NV*sizeof(int));
  sin_=malloc((size_t)K*NV);
  spn=malloc((size_t)K*NV*sizeof(short));
  slen=malloc((size_t)K*sizeof(int)); sB=malloc((size_t)K*sizeof(int));
  np=malloc((size_t)K*NV*sizeof(int));
  nin=malloc((size_t)K*NV);
  npn=malloc((size_t)K*NV*sizeof(short));
  nlen=malloc((size_t)K*sizeof(int)); nB=malloc((size_t)K*sizeof(int));
  int maxc=K*13;
  cpar=malloc((size_t)maxc*sizeof(int)); cw=malloc((size_t)maxc*sizeof(int));
  cB=malloc((size_t)maxc*sizeof(int)); cpre=malloc((size_t)maxc*sizeof(int));
  clock_t t0=clock();

  /* init: single vertex states */
  int nb=NV;
  for(int s=0;s<nb;s++){
    int v=s;
    sp[(size_t)s*NV+0]=v; slen[s]=1;
    unsigned char*in=sin_+(size_t)s*NV; memset(in,0,NV);
    short*pn=spn+(size_t)s*NV; memset(pn,0,NV*sizeof(short));
    in[v]=1;
    int b=0;
    for(int k=0;k<6;k++){int u=adj[v][k]; if(pn[u]==0){pn[u]=1;b++;}}
    sB[s]=b;
  }
  bestlen=1; bestpath[0]=sp[0];

  for(int depth=2; depth<=NV; depth++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    int nc=0;
    for(int s=0;s<nb && nc<maxc-13;s++){
      int *P=sp+(size_t)s*NV; unsigned char*in=sin_+(size_t)s*NV; short*pn=spn+(size_t)s*NV;
      int L=slen[s], B=sB[s];
      for(int e=0;e<2;e++){
        int endv = e? P[L-1] : P[0];
        for(int k=0;k<6;k++){
          int w=adj[endv][k];
          if(in[w]) continue;
          if(pn[w]!=1) continue;
          int Bn=B-1;
          for(int t=0;t<6;t++){int u=adj[w][t]; if(!in[u] && pn[u]==0) Bn++;}
          cpar[nc]=s; cw[nc]=w; cB[nc]=Bn; cpre[nc]=e; nc++;
        }
      }
    }
    if(nc==0) break;
    /* select K smallest B */
    memset(cnt,0,sizeof(int)*(NV+2));
    for(int i=0;i<nc;i++) cnt[cB[i]]++;
    int take=0, thr=0;
    for(int b=0;b<=NV;b++){ if(take+cnt[b]>=K){ thr=b; break;} take+=cnt[b]; }
    if(nc<=K){thr=NV+1;take=0;} int need=K-take;
    /* gather: all with B<thr, then random 'need' with B==thr */
    int m=0;
    for(int i=0;i<nc;i++) if(cB[i]<thr) cpar[m]=cpar[i], cw[m]=cw[i], cB[m]=cB[i], cpre[m]=cpre[i], m++;
    int m1=m;
    int seen=0;
    for(int i=0;i<nc;i++) if(cB[i]==thr){ seen++; if(rnd(seen)<need){ if(m<maxc){ cpar[m]=cpar[i]; cw[m]=cw[i]; cB[m]=cB[i]; cpre[m]=cpre[i]; m++; } } }
    /* materialize */
    int nn=0;
    for(int i=0;i<m;i++){
      int p=cpar[i], w=cw[i], L=slen[p];
      int *dst=np+(size_t)nn*NV; unsigned char*din=nin+(size_t)nn*NV; short*dpn=npn+(size_t)nn*NV;
      int *src=sp+(size_t)p*NV; unsigned char*sin2=sin_+(size_t)p*NV; short*spn2=spn+(size_t)p*NV;
      if(cpre[i]==0){ dst[0]=w; memcpy(dst+1,src,L*sizeof(int)); }
      else { memcpy(dst,src,L*sizeof(int)); dst[L]=w; }
      memcpy(din,sin2,NV); memcpy(dpn,spn2,NV*sizeof(short));
      din[w]=1;
      for(int t=0;t<6;t++) dpn[adj[w][t]]++;
      nlen[nn]=L+1; nB[nn]=cB[i];
      nn++;
    }
    /* swap */
    { int *t1=np; np=sp; sp=t1;
      unsigned char*t2=nin; nin=sin_; sin_=t2;
      short*t3=npn; npn=spn; spn=t3;
      int *t4=nlen; nlen=slen; slen=t4;
      int *t5=nB; nB=sB; sB=t5; }
    nb=nn;
    if(slen[0]>bestlen){ bestlen=slen[0]; memcpy(bestpath,sp,slen[0]*sizeof(int));
      fprintf(stderr,"depth %d best %d t=%.1f\n",depth,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
  }
  fprintf(stderr,"FINAL best %d\n",bestlen);
  FILE*f=fopen("beam.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i]; fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
  return 0;
}
