#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define PB 1100
#define OFF 550

int nb[N][6];
static int W;
static unsigned char *used, *cnt, *used2, *cnt2;
static unsigned short *path, *path2;
static int *plo, *phi, *plo2, *phi2;

static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

#define U(i,v) used[(size_t)(i)*N + (v)]
#define C(i,v) cnt[(size_t)(i)*N + (v)]
#define P(i,j) path[(size_t)(i)*PB + (j)]

static int heur;
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int bestbuf[PB]; static int bestlen=0;
static void savebest(const char*p){
  FILE*f=fopen(p,"w");
  for(int i=0;i<bestlen;i++){
    int id=bestbuf[i];
    int x=id/(NY*NZ), r=id%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

typedef struct { long long sc; int par; unsigned char end; unsigned short v; } Cand;
static Cand *cand; static int ncap, capmax;
static void addcand(long long sc,int par,int end,int v){
  if(ncap>=capmax) return;
  cand[ncap].sc=sc; cand[ncap].par=par; cand[ncap].end=end; cand[ncap].v=v; ncap++;
}
static int cmpcand(const void*a,const void*b){
  long long x=((const Cand*)a)->sc, y=((const Cand*)b)->sc;
  return (x<y)?1:((x>y)?-1:0);
}

/* score a candidate v at state i, computed on current state */
static long long score(int i,int v,int end){
  int ws=0, fr=0, e=0;
  for(int t=0;t<6;t++){int w=nb[v][t]; if(!U(i,w)){ fr++; if(C(i,w)==0) ws++; }}
  long long sc;
  switch(heur){
    case 0: sc=0; break;
    case 1: sc=-ws; break;                 /* warnsdorff min free-next */
    case 2: sc=4LL*(-ws)+fr; break;
    case 3: sc=-fr; break;
    case 4: sc=fr; break;
    default: sc=-ws;
  }
  if(heur>=5){
    /* after-add extension count at both ends */
    /* simulate add */
    U(i,v)=1; for(int t=0;t<6;t++) C(i,nb[v][t])++;
    for(int t=0;t<6;t++){int w=nb[v][t]; if(!U(i,w)&&C(i,w)==1) e++;}
    int u2 = end? P(i,phi[i]-1) : P(i,plo[i]);
    for(int t=0;t<6;t++){int w=nb[u2][t]; if(!U(i,w)&&C(i,w)==1) e++;}
    U(i,v)=0; for(int t=0;t<6;t++) C(i,nb[v][t])--;
    sc = -4LL*ws + 2LL*e + fr;
  }
  return sc;
}

int main(int argc,char**argv){
  W = argc>1? atoi(argv[1]) : 500;
  heur = argc>2? atoi(argv[2]) : 1;
  rs = argc>3? strtoull(argv[3],0,10) : 12345ULL;
  double tlimit = argc>4? atof(argv[4]) : 20.0;
  if(!rs) rs=1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int id=(x*NY+y)*NZ+z; int k=0;
    nb[id][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[id][k++]=(x*NY+(y+1)%NY)*NZ+z;
    nb[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    nb[id][k++]=(x*NY+y)*NZ+(z+1)%NZ;
    nb[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
  used = calloc((size_t)W*N,1); cnt = calloc((size_t)W*N,1);
  used2 = calloc((size_t)W*N,1); cnt2 = calloc((size_t)W*N,1);
  path = malloc((size_t)W*PB*2); path2 = malloc((size_t)W*PB*2);
  plo = malloc(W*sizeof(int)); phi = malloc(W*sizeof(int));
  plo2 = malloc(W*sizeof(int)); phi2 = malloc(W*sizeof(int));
  capmax = 14*W+16;
  cand = malloc(sizeof(Cand)*capmax);
  double t0=now();
  int round=0;
  while(now()-t0<tlimit){
    round++;
    memset(used,0,(size_t)W*N); memset(cnt,0,(size_t)W*N);
    for(int i=0;i<W;i++){
      int v=rnd(N);
      U(i,v)=1; for(int k=0;k<6;k++) C(i,nb[v][k])++;
      P(i,OFF)=v; plo[i]=OFF; phi[i]=OFF+1;
    }
    int nst=W, len=1;
    while(nst>0){
      ncap=0;
      for(int i=0;i<nst;i++){
        int u=P(i,phi[i]-1);
        for(int k=0;k<6;k++){ int v=nb[u][k]; if(U(i,v)||C(i,v)!=1) continue;
          long long sc=score(i,v,0); sc=(sc<<14)+(long long)(xr()&16383); addcand(sc,i,0,v); }
        u=P(i,plo[i]);
        for(int k=0;k<6;k++){ int v=nb[u][k]; if(U(i,v)||C(i,v)!=1) continue;
          long long sc=score(i,v,1); sc=(sc<<14)+(long long)(xr()&16383); addcand(sc,i,1,v); }
      }
      if(ncap==0) break;
      qsort(cand,ncap,sizeof(Cand),cmpcand);
      int ns = ncap<W? ncap: W;
      for(int j=0;j<ns;j++){
        int par=cand[j].par, end=cand[j].end, v=cand[j].v;
        memcpy(&used2[(size_t)j*N],&used[(size_t)par*N],N);
        memcpy(&cnt2[(size_t)j*N],&cnt[(size_t)par*N],N);
        memcpy(&path2[(size_t)j*PB],&path[(size_t)par*PB],PB*2);
        plo2[j]=plo[par]; phi2[j]=phi[par];
        used2[(size_t)j*N+v]=1; for(int t=0;t<6;t++) cnt2[(size_t)j*N+nb[v][t]]++;
        if(end==0) path2[(size_t)j*PB+phi2[j]++]=v;
        else path2[(size_t)j*PB+(--plo2[j])]=v;
      }
      { unsigned char*t=used; used=used2; used2=t; }
      { unsigned char*t=cnt; cnt=cnt2; cnt2=t; }
      { unsigned short*t=path; path=path2; path2=t; }
      { int*t=plo; plo=plo2; plo2=t; }
      { int*t=phi; phi=phi2; phi2=t; }
      nst=ns; len++;
      if(len>bestlen){
        bestlen=len;
        for(int i=0;i<len;i++) bestbuf[i]=P(0,plo[0]+i);
        savebest("/work/best.txt");
        fprintf(stderr,"round %d len %d t %.2f\n",round,bestlen,now()-t0);
      }
    }
  }
  fprintf(stderr,"done best %d rounds %d\n",bestlen,round);
  savebest("/work/best.txt");
  return 0;
}
