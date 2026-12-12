#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define NMAX 256
static int n = 178;
static int a[NMAX];
static int C[NMAX];
static long long E;
static long long bestE;
static int bestSeq[NMAX];
static int tabu[NMAX];
static long long delta[NMAX];
static uint64_t zkey[NMAX], zdelta[NMAX];
static uint64_t *htab = 0;
static size_t hsize = 0, hcount = 0;

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr() % (uint64_t)m); }

static void full_eval(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void compute_deltas(void){
  for(int i=0;i<n;i++){
     int ai=a[i]; long long d=0;
     for(int k=1;k<n;k++){
        int s=0; int jp=i+k, jm=i-k;
        if(jp<n) s+=a[jp];
        if(jm>=0) s+=a[jm];
        int dC=-2*ai*s;
        d += 2*(long long)C[k]*dC + (long long)dC*dC;
     }
     delta[i]=d;
  }
}

static inline void apply_flip(int bi){
  int ai=a[bi];
  for(int k=1;k<n;k++){ int s=0; int jp=bi+k,jm=bi-k; if(jp<n)s+=a[jp]; if(jm>=0)s+=a[jm]; C[k]+= -2*ai*s; }
  a[bi]=-ai;
  E+=delta[bi];
}

static uint64_t curhash(void){
  uint64_t h=0;
  for(int i=0;i<n;i++) h ^= zkey[i] ^ (a[i]>0?0:zdelta[i]);
  return h;
}

static inline int ht_probe(uint64_t h){
  size_t idx = (size_t)((h*0x9E3779B97F4A7C15ULL)>>20) & (hsize-1);
  for(int t=0;t<8;t++){
     uint64_t v = htab[idx];
     if(v==0) return 0;
     if(v==h) return 1;
     idx=(idx+1)&(hsize-1);
  }
  return 0;
}
static inline void ht_put(uint64_t h){
  if(hcount*10 > hsize*6){ memset(htab,0,hsize*sizeof(uint64_t)); hcount=0; }
  size_t idx = (size_t)((h*0x9E3779B97F4A7C15ULL)>>20) & (hsize-1);
  for(int t=0;t<64;t++){
     if(htab[idx]==0){ htab[idx]=h; hcount++; return; }
     if(htab[idx]==h) return;
     idx=(idx+1)&(hsize-1);
  }
}

int main(int argc,char**argv){
  // args: seconds seed out strategy noImp tenure pert
  double seconds = argc>1? atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*6364136223846793005ULL + 1442695040888963407ULL;
  const char*out = argc>3? argv[3]:"best.txt";
  int strat = argc>4? atoi(argv[4]) : 0;
  int noImpParam = argc>5? atoi(argv[5]) : 2000;
  int tenParam   = argc>6? atoi(argv[6]) : 0;
  int pertMode   = argc>7? atoi(argv[7]) : 1;
  int asp = argc>9? atoi(argv[9]) : 1;
  if(argc>8) n = atoi(argv[8]);
  if(n>NMAX-1) n=NMAX-1;
  bestE = 1LL<<60;
  FILE*f=fopen(out,"r");
  if(f){ char buf[NMAX+10]; if(fscanf(f,"%s",buf)==1 && (int)strlen(buf)==n){ for(int i=0;i<n;i++) a[i]= buf[i]=='+'?1:-1; full_eval(); if(E<bestE){bestE=E; memcpy(bestSeq,a,sizeof(int)*n);} } fclose(f);}
  for(int i=0;i<n;i++){ zkey[i]=xr(); zdelta[i]=xr(); }
  if(strat==1){ hsize = 1u<<24; htab = calloc(hsize,sizeof(uint64_t)); if(!htab){fprintf(stderr,"alloc fail\n");return 1;} }
  clock_t t0=clock();
  long long iters=0, restarts=0;
  int tenureBase = tenParam>0? tenParam : n/10;
  if(tenureBase<3) tenureBase=3;
  while( (double)(clock()-t0)/CLOCKS_PER_SEC < seconds ){
     restarts++;
     if(bestE < (1LL<<60) && pertMode && (xr()&1)) {
        memcpy(a,bestSeq,sizeof(int)*n);
        int k = 1 + rnd(n/4 + 1);
        for(int j=0;j<k;j++){ int p=rnd(n); a[p]=-a[p]; }
     } else {
        for(int i=0;i<n;i++) a[i]= (xr()&1)?1:-1;
     }
     full_eval();
     for(int i=0;i<n;i++) tabu[i]=0;
     long long runBest=E; int lastImp=0;
     uint64_t h = (strat==1)? curhash():0;
     int walkLimit = noImpParam;
     for(int it=1;;it++){
        compute_deltas();
        int bi=-1; long long bd=0;
        if(strat==0){
           for(int i=0;i<n;i++){
              if(tabu[i]>it && (asp==0 || E+delta[i] >= bestE)) continue;
              if(bi<0 || delta[i]<bd || (delta[i]==bd && (xr()&1))){ bi=i; bd=delta[i]; }
           }
           if(bi<0){ for(int i=0;i<n;i++){ if(bi<0 || delta[i]<bd){ bi=i; bd=delta[i]; } } }
        } else {
           // self-avoiding walk: pick best non-visited neighbour
           for(int i=0;i<n;i++){
              if(ht_probe(h ^ zdelta[i])) continue;
              if(bi<0 || delta[i]<bd || (delta[i]==bd && (xr()&1))){ bi=i; bd=delta[i]; }
           }
           if(bi<0) break;
        }
        if(strat==1){ ht_put(h); h ^= zdelta[bi]; }
        apply_flip(bi);
        tabu[bi]= it + tenureBase + rnd(tenureBase+1);
        iters++;
        if(E<runBest){ runBest=E; lastImp=it; }
        if(E<bestE){ bestE=E; memcpy(bestSeq,a,sizeof(int)*n); save(out);
           fprintf(stderr,"E=%lld it=%d restart=%lld t=%.1f\n",bestE,it,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC); }
        if(it-lastImp>walkLimit) break;
     }
  }
  fprintf(stderr,"iters=%lld restarts=%lld bestE=%lld\n",iters,restarts,bestE);
  if(bestE < (1LL<<60)){ memcpy(a,bestSeq,sizeof(int)*n); save(out); }
  return 0;
}
