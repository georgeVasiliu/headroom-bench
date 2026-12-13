#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <stdint.h>

#ifndef NN
#define NN 178
#endif
#define N NN
#define PAD 512
#define HBITS 22
#define HSIZE (1u<<HBITS)
#define HMASK (HSIZE-1)

static int bp_arr[2*PAD+N+8];
static int *bp = bp_arr+PAD;
static int a[N+2];
static int C[N];
static long long E, bestE;
static int bestA[N+2];
static uint64_t rkey[N+2];
static uint64_t *htab;
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }

static long long fullE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; e+=(long long)s*s; }
  return e;
}
static void loadA(const int *src){
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++){ a[i]=src[i]; bp[i]=src[i]; }
  E=fullE();
}
static inline int deltaOf(int i){
  int ai=bp[i]; int d=0;
  for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d += t*(t-C[k]); }
  return 4*d;
}
static inline void applyFlip(int i,int d){
  int ai=bp[i];
  for(int k=1;k<N;k++){ C[k] += -2*ai*(bp[i-k]+bp[i+k]); }
  bp[i]=-ai; a[i]=-ai; E += d;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline uint64_t curHash(void){ uint64_t h=0; for(int i=1;i<=N;i++) if(a[i]<0) h^=rkey[i]; return h?h:1; }

static int d[N+2];

int main(int argc,char**argv){
  rs = 88172645463325252ull ^ (strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull);
  if(!rs) rs=12345;
  double tlim=atof(argv[2]);
  int walkLen=atoi(argv[3]);
  int maxStall=atoi(argv[4]);
  int pertMax=atoi(argv[5]);
  clock_t t0=clock();
  for(int i=1;i<=N;i++){ rkey[i]=rnd()|1; if(rkey[i]==0) rkey[i]=0x9E3779B97F4A7C15ull; }
  htab=(uint64_t*)calloc(HSIZE,sizeof(uint64_t));
  if(!htab){fprintf(stderr,"alloc fail\n");return 1;}
  bestE=1LL<<60;
  int tmp[N+2];
  for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
  loadA(tmp);
  long long walks=0, totalsteps=0;
  while((double)(clock()-t0) < tlim*CLOCKS_PER_SEC){
    walks++;
    memset(htab,0,HSIZE*sizeof(uint64_t));
    /* choose start: perturbed global best or random */
    if(bestE < (1LL<<59) && (rnd()&1)){
      memcpy(tmp,bestA,sizeof bestA);
      int p=1+rndint(pertMax);
      for(int j=0;j<p;j++){ int i=1+rndint(N); tmp[i]=-tmp[i]; }
    } else {
      for(int i=1;i<=N;i++) tmp[i]=(rnd()&1)?1:-1;
    }
    loadA(tmp);
    uint64_t h=curHash();
    /* insert */
    { uint32_t idx=(uint32_t)(h&HMASK); while(htab[idx]&&htab[idx]!=h) idx=(idx+1)&HMASK; htab[idx]=h; }
    int stall=0;
    for(int step=1; step<=walkLen; step++){
      totalsteps++;
      for(int i=1;i<=N;i++) d[i]=deltaOf(i);
      int chosen=-1; int chosenD=0;
      for(int tries=0;tries<N;tries++){
        int bi=-1,bd=INT_MAX;
        for(int i=1;i<=N;i++){ if(d[i]==INT_MIN) continue; if(d[i]<bd){bd=d[i];bi=i;} }
        if(bi<0) break;
        uint64_t nh=h^rkey[bi];
        if(nh==0) nh=1;
        uint32_t idx=(uint32_t)(nh&HMASK);
        int found=0;
        while(htab[idx]){ if(htab[idx]==nh){found=1;break;} idx=(idx+1)&HMASK; }
        if(!found){ chosen=bi; chosenD=bd; h=nh;
          uint32_t j2=(uint32_t)(nh&HMASK); while(htab[j2]) j2=(j2+1)&HMASK; htab[j2]=nh;
          break; }
        d[bi]=INT_MIN; /* skip */
      }
      if(chosen<0) break; /* dead end */
      applyFlip(chosen,chosenD);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest("/work/best.txt"); stall=0; }
      else { stall++; if(stall>maxStall) break; }
      if(((totalsteps)&255)==0 && (double)(clock()-t0) >= tlim*CLOCKS_PER_SEC) break;
    }
  }
  fprintf(stderr,"bestE=%lld walks=%lld steps=%lld\n",bestE,walks,totalsteps);
  saveBest("/work/best.txt");
  printf("%lld\n",bestE);
  return 0;
}
