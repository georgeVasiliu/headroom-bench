#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int NX=7,NY=8,NZ=9,NV;
static int nbr[504*6];
static int pos[504], cnt[504], path[504], m;
static int best[504], bestm;
static unsigned long long rs=1234567891234567ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static double t0,tlim;

static void init(void){
  int x,y,z;
  NV=NX*NY*NZ;
  for(z=0;z<NZ;z++)for(y=0;y<NY;y++)for(x=0;x<NX;x++){
    int v=x+NX*(y+NY*z); int *p=nbr+6*v;
    p[0]=((x+1)%NX)+NX*(y+NY*z);
    p[1]=((x+NX-1)%NX)+NX*(y+NY*z);
    p[2]=x+NX*(((y+1)%NY)+NY*z);
    p[3]=x+NX*(((y+NY-1)%NY)+NY*z);
    p[4]=x+NX*(y+NY*((z+1)%NZ));
    p[5]=x+NX*(y+NY*((z+NZ-1)%NZ));
  }
}
static inline void addv(int v){ path[m]=v; pos[v]=m; m++; int k; for(k=0;k<6;k++) cnt[nbr[6*v+k]]++; }

/* walk with periodic pattern; returns length reached */
static int walk(const int*pat,int L,int start){
  int i,k,t;
  memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt)); m=0;
  addv(start);
  for(t=0;;t++){
    int e=path[m-1];
    int u=nbr[6*e+pat[t%L]];
    if(pos[u]>=0) break;
    if(cnt[u]!=1) break;
    addv(u);
    if(m>NV) break;
  }
  (void)i;(void)k;
  return m;
}
static void try_save(int len){
  if(len>bestm){ bestm=len; memcpy(best,path,sizeof(int)*len); }
}

static int pat[20];
int main(int argc,char**argv){
  tlim=(argc>1)?atof(argv[1]):10.0;
  if(argc>2) rs^=(unsigned long long)atoi(argv[2])*0x9E3779B97F4A7C15ULL;
  init(); t0=now(); bestm=0;
  /* exhaustive patterns length 1..6 */
  int L, total=0;
  for(L=1;L<=6;L++){
    long long n=1; int i; for(i=0;i<L;i++) n*=6;
    long long code;
    for(code=0;code<n;code++){
      long long c=code;
      for(i=0;i<L;i++){ pat[i]=(int)(c%6); c/=6; }
      int len=walk(pat,L,0);
      total++;
      try_save(len);
    }
    fprintf(stderr,"L=%d done best=%d\n",L,bestm);
  }
  fprintf(stderr,"exhaustive done, best=%d\n",bestm);
  /* random patterns length 7..24 */
  long it=0;
  while(now()-t0<tlim){
    it++;
    int L2=7+rnd(18), i;
    for(i=0;i<L2;i++) pat[i]=rnd(6);
    int len=walk(pat,L2,0);
    try_save(len);
  }
  fprintf(stderr,"random iters %ld best=%d\n",it,bestm);
  FILE*f=fopen("pat.txt","w");
  for(int i=0;i<bestm;i++){ int v=best[i]; int z=v/(NX*NY), r=v%(NX*NY), y=r/NX, x=r%NX; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  printf("%d\n",bestm);
  return 0;
}
