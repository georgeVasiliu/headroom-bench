#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define OFF N
#define PAD (4*N+16)

static unsigned long long s0, s1;
static inline unsigned long long rotl(const unsigned long long x, int k){ return (x<<k)|(x>>(64-k)); }
static inline unsigned long long nextr(void){
  const unsigned long long result = s0+s1;
  const unsigned long long t = s1<<17;
  s1 ^= s0; s0 = rotl(s0,49)^t^(t<<21);
  return result;
}
static void seedrng(unsigned long long s){ s0 = s*0x9E3779B97F4A7C15ULL+1; s1 = (s+12345)*0xD1342543DE82EF95ULL+7; for(int i=0;i<20;i++) nextr(); }

static int b[PAD], C[N], D[N];
static long long E;
static int dEarr[N+1], S[N+1], U[N+1];
static int c1tab[N+1], c2tab[N+1];

static void recompute(void){
  E = 0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=1;i+k<=N;i++) c += b[OFF+i]*b[OFF+i+k];
    C[k]=c; E += (long long)c*c;
  }
}
static inline void applyFlip(int pos){
  int bi=b[OFF+pos]; int *p=b+OFF+pos;
  long long dE=0;
  for(int k=1;k<N;k++){
    int d = -2*bi*(p[-k]+p[k]);
    D[k]=d;
    dE += (long long)d*(2*C[k]+d);
  }
  for(int k=1;k<N;k++) C[k]+=D[k];
  b[OFF+pos]=-bi;
  E+=dE;
}
static int bestb[N+1];
static long long bestE;
static const char *outfile;
static void saveresult(void){
  char buf[N+2];
  for(int i=1;i<=N;i++) buf[i-1] = b[OFF+i]>0?'+':'-';
  buf[N]=0;
  FILE *f=fopen(outfile,"w"); if(!f) return;
  fprintf(f,"%s\n",buf); fclose(f);
  for(int i=1;i<=N;i++) bestb[i]=b[OFF+i];
  bestE=E;
}
static void randomInit(void){
  memset(b,0,sizeof(b));
  for(int i=1;i<=N;i++) b[OFF+i] = (nextr()&1)?1:-1;
}
static inline void evalAll(void){
  for(int i=1;i<=N;i++){S[i]=0;U[i]=0;}
  for(int k=1;k<N;k++){
    int ck=C[k];
    const int *lo=b+OFF-k, *hi=b+OFF+k;
    for(int i=1;i<=N;i++){
      int x=lo[i], y=hi[i];
      S[i]+=ck*(x+y);
      U[i]+=x*y;
    }
  }
  for(int i=1;i<=N;i++)
    dEarr[i] = -4*b[OFF+i]*S[i] + 4*(c1tab[i]+c2tab[i]) + 8*U[i];
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  outfile = argc>3?argv[3]:"best.txt";
  int tmin = argc>4?atoi(argv[4]):8;
  int tmax = argc>5?atoi(argv[5]):16;
  int patience = argc>6?atoi(argv[6]):50000;
  int kickbits = argc>7?atoi(argv[7]):10;
  seedrng(seed);
  for(int i=1;i<=N;i++){ c1tab[i]=(i-1<N-1)?(i-1):(N-1); c2tab[i]=(N-i<N-1)?(N-i):(N-1); }
  clock_t start=clock();
  bestE = 1LL<<60;
  long iters=0, restarts=0;
  static int tabu[N+1];
  randomInit(); recompute(); saveresult();
  long lastimp=0, it=0;
  while(1){
    if((double)(clock()-start)/CLOCKS_PER_SEC > tlimit) break;
    memset(tabu,0,sizeof(tabu));
    lastimp=it;
    while(1){
      it++;
      evalAll();
      int besti=-1, bestval=0;
      for(int i=1;i<=N;i++){
        if(tabu[i]>it) continue;
        if(besti<0 || dEarr[i]<bestval){ besti=i; bestval=dEarr[i]; }
      }
      if(besti<0){ for(int i=1;i<=N;i++){ if(besti<0||dEarr[i]<bestval){besti=i;bestval=dEarr[i];} } }
      applyFlip(besti);
      tabu[besti] = it + tmin + (int)(nextr()%(unsigned)(tmax-tmin+1));
      iters++;
      if(E<bestE){ saveresult(); lastimp=it; }
      if(it-lastimp>patience) break;
      if((iters & 1023)==0){ if((double)(clock()-start)/CLOCKS_PER_SEC > tlimit) break; }
      if((iters & 65535)==0) fprintf(stderr,"it=%ld bestE=%lld E=%lld\n",iters,bestE,E);
    }
    restarts++;
    fprintf(stderr,"restart %ld bestE=%lld iters=%ld t=%.1f\n",restarts,bestE,iters,(double)(clock()-start)/CLOCKS_PER_SEC);
    for(int i=1;i<=N;i++) b[OFF+i]=bestb[i];
    for(int j=0;j<kickbits;j++){ int p=1+(int)(nextr()%(unsigned)N); b[OFF+p]=-b[OFF+p]; }
    recompute();
  }
  for(int i=1;i<=N;i++) b[OFF+i]=bestb[i];
  E=bestE; saveresult();
  printf("BEST %lld merit %.4f iters=%ld restarts=%ld rate=%.0f/s\n",bestE,(double)N*N/(2.0*bestE),iters,restarts,(double)iters/((double)(clock()-start)/CLOCKS_PER_SEC));
  return 0;
}
