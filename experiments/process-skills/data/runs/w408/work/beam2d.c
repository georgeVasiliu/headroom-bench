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
static void loadbest(const char*p){
  FILE*f=fopen(p,"r");
  if(!f) return;
  int x,y,z,c=0;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){
    if(x<0||x>=NX||y<0||y>=NY||z<0||z>=NZ) break;
    bestbuf[c++]=(x*NY+y)*NZ+z;
  }
  fclose(f);
  bestlen=c;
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

static int wr=8, rr=8;

static long long score(int i,int v){
  int ws=0;
  for(int t=0;t<6;t++){int w=nb[v][t]; if(!U(i,w)&&C(i,w)==0) ws++;}
  return -((long long)ws*wr) + (long long)(xr()%rr);
}

/* pool */
#define POOL 24
static int pool[POOL][PB]; static int poollen[POOL]; static int npool=0;

static void pooladd(int *pp,int len){
  if(len<bestlen-6) return;
  /* check duplicate */
  for(int i=0;i<npool;i++) if(poollen[i]==len && memcmp(pool[i],pp,len*sizeof(int))==0) return;
  if(npool<POOL){ memcpy(pool[npool],pp,len*sizeof(int)); poollen[npool]=len; npool++; return; }
  int wi=0; for(int i=1;i<npool;i++) if(poollen[i]<poollen[wi]) wi=i;
  if(len>poollen[wi]){ memcpy(pool[wi],pp,len*sizeof(int)); poollen[wi]=len; }
}

int main(int argc,char**argv){
  W = argc>1? atoi(argv[1]) : 200;
  double tlimit = argc>2? atof(argv[2]) : 20.0;
  rs = argc>3? strtoull(argv[3],0,10) : 12345ULL;
  if(argc>4) wr=atoi(argv[4]);
  if(argc>5) rr=atoi(argv[5]);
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
  loadbest("/work/best.txt");
  double t0=now();
  long long rounds=0;
  int seedbuf[PB];
  while(now()-t0<tlimit){
    rounds++;
    int slen=0;
    int fresh = (npool==0) || (rnd(100)<8);
    if(fresh){
      int v=rnd(N); seedbuf[0]=v; slen=1;
    } else {
      int pi = (rnd(100)<60)? 0 : rnd(npool);
      /* pool sorted? not necessarily; pick best with prob */
      if(pi!=0){ pi=rnd(npool); }
      slen=poollen[pi];
      memcpy(seedbuf,pool[pi],slen*sizeof(int));
      int window = 60;
      int cut = rnd(window+1);
      int nl = slen-cut;
      if(nl<1) nl=1;
      slen=nl;
    }
    { int seen[N]; memset(seen,0,sizeof seen); int bad=0;
      for(int i=0;i<slen;i++){int v=seedbuf[i]; if(v<0||v>=N||seen[v])bad=1; else seen[v]=1;}
      if(bad){ fprintf(stderr,"BADSEED round %lld slen %d npool %d\n",rounds,slen,npool); for(int i=0;i<slen;i++)fprintf(stderr,"%d ",seedbuf[i]); fprintf(stderr,"\n"); exit(2);} }
    /* init beam with this single seed */
    memset(used,0,N); memset(cnt,0,N);
    for(int i=0;i<slen;i++){int v=seedbuf[i]; U(0,v)=1; for(int k=0;k<6;k++) C(0,nb[v][k])++;}
    for(int i=0;i<slen;i++) P(0,OFF+i)=seedbuf[i];
    plo[0]=OFF; phi[0]=OFF+slen;
    int nst=1, len=slen;
    while(nst>0){
      ncap=0;
      for(int i=0;i<nst;i++){
        int u=P(i,phi[i]-1);
        for(int k=0;k<6;k++){ int v=nb[u][k]; if(U(i,v)||C(i,v)!=1) continue;
          addcand(score(i,v),i,0,v); }
        u=P(i,plo[i]);
        for(int k=0;k<6;k++){ int v=nb[u][k]; if(U(i,v)||C(i,v)!=1) continue;
          addcand(score(i,v),i,1,v); }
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
    }
    if(nst>0){ /* should not happen */ }
    int reslen=len;
    { int seen[N]; memset(seen,0,sizeof seen); int bad=0;
      for(int i=0;i<len;i++){int v=P(0,plo[0]+i); if(v<0||v>=N||seen[v])bad=1; else seen[v]=1;}
      if(bad||len>N){ fprintf(stderr,"BAD round %lld len %d slen %d\n",rounds,len,slen); exit(1);} }
    if(reslen>bestlen){
      bestlen=reslen;
      for(int i=0;i<reslen;i++) bestbuf[i]=P(0,plo[0]+i);
      savebest("/work/best.txt");
      fprintf(stderr,"r %lld len %d t %.2f\n",rounds,bestlen,now()-t0);
    }
    /* add several states to pool: state0 and random ones */
    for(int j=0;j<nst && j<3;j++){
      int *pp=malloc(PB*sizeof(int));
      for(int i=0;i<len;i++) pp[i]=P(j,plo[j]+i);
      pooladd(pp,len);
      free(pp);
    }
  }
  fprintf(stderr,"done best %d rounds %lld npool %d\n",bestlen,rounds,npool);
  savebest("/work/best.txt");
  return 0;
}
