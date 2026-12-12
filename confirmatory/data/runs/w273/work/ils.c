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
  const unsigned long long r = s0+s1; const unsigned long long t = s1<<17;
  s1 ^= s0; s0 = rotl(s0,49)^t^(t<<21); return r;
}
static inline double urand(void){ return (nextr()>>11)*(1.0/9007199254740992.0); }
static void seedrng(unsigned long long s){ s0 = s*0x9E3779B97F4A7C15ULL+1; s1=(s+12345)*0xD1342543DE82EF95ULL+7; for(int i=0;i<20;i++) nextr(); }

static int b[PAD], C[N], D[N];
static long long E;
static int dEarr[N+1], S[N+1], U[N+1];
static int c1tab[N+1], c2tab[N+1];

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=b[OFF+i]*b[OFF+i+k]; C[k]=c; E+=(long long)c*c; }
}
static inline void applyFlip(int pos){
  int bi=b[OFF+pos]; int *p=b+OFF+pos; long long dE=0;
  for(int k=1;k<N;k++){ int d=-2*bi*(p[-k]+p[k]); D[k]=d; dE+=(long long)d*(2*C[k]+d); }
  for(int k=1;k<N;k++) C[k]+=D[k];
  b[OFF+pos]=-bi; E+=dE;
}
static inline void evalAll(void){
  for(int i=1;i<=N;i++){S[i]=0;U[i]=0;}
  for(int k=1;k<N;k++){
    int ck=C[k]; const int *lo=b+OFF-k, *hi=b+OFF+k;
    for(int i=1;i<=N;i++){ int x=lo[i], y=hi[i]; S[i]+=ck*(x+y); U[i]+=x*y; }
  }
  for(int i=1;i<=N;i++) dEarr[i] = -4*b[OFF+i]*S[i] + 4*(c1tab[i]+c2tab[i]) + 8*U[i];
}

static int bestb[N+1];
static long long bestE;
static const char *outfile;
static void saveresult(void){
  char buf[N+2];
  for(int i=1;i<=N;i++) buf[i-1]= b[OFF+i]>0?'+':'-';
  buf[N]=0;
  FILE *f=fopen(outfile,"w"); if(!f) return; fprintf(f,"%s\n",buf); fclose(f);
  for(int i=1;i<=N;i++) bestb[i]=b[OFF+i];
  bestE=E;
}
static void randomInit(void){ memset(b,0,sizeof(b)); for(int i=1;i<=N;i++) b[OFF+i]=(nextr()&1)?1:-1; }

/* steepest descent with 1-flip and 2-flip moves */
static long pairscans=0;
static void localopt(void){
  while(1){
    evalAll();
    int bi=-1,bv=0;
    for(int i=1;i<=N;i++) if(bi<0||dEarr[i]<bv){bi=i;bv=dEarr[i];}
    if(bv<0){ applyFlip(bi); continue; }
    long long bestp=0; int pi=-1,pj=-1;
    pairscans++;
    for(int i=1;i<=N;i++){
      int bim=b[OFF+i]; int *p=b+OFF+i;
      for(int j=i+1;j<=N;j++){
        int m=j-i; int bjm=b[OFF+j];
        int dim=-2*bim*(p[-m]+p[m]);
        int djm=-2*bjm*(b[OFF+j-m]+b[OFF+j+m]);
        long long d=(long long)dEarr[i]+dEarr[j]+8*bim*bjm*(C[m]+dim+djm)+16;
        if(d<bestp){bestp=d;pi=i;pj=j;}
      }
    }
    if(pi<0) return;
    applyFlip(pi); applyFlip(pj);
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  outfile = argc>3?argv[3]:"best.txt";
  int kmin = argc>4?atoi(argv[4]):2;
  int kmax = argc>5?atoi(argv[5]):4;
  double acc = argc>6?atof(argv[6]):0.0;
  seedrng(seed);
  for(int i=1;i<=N;i++){ c1tab[i]=(i-1<N-1)?(i-1):(N-1); c2tab[i]=(N-i<N-1)?(N-i):(N-1); }
  clock_t start=clock();
  bestE=1LL<<60;
  int cursol[N+1];
  long iters=0;
  randomInit(); recompute(); localopt();
  if(E<bestE) saveresult();
  for(int i=1;i<=N;i++) cursol[i]=b[OFF+i];
  long long curE=E;
  long long sinceimp=0;
  while(1){
    if((clock()-start) > (clock_t)(tlimit*CLOCKS_PER_SEC)) break;
    /* kick */
    int kk = kmin + (int)(nextr()%(unsigned)(kmax-kmin+1));
    for(int j=0;j<kk;j++){ int p=1+(int)(nextr()%(unsigned)N); b[OFF+p]=-b[OFF+p]; }
    recompute();
    localopt();
    iters++;
    sinceimp++;
    if(E<curE || urand()<acc){ curE=E; for(int i=1;i<=N;i++) cursol[i]=b[OFF+i]; }
    else { for(int i=1;i<=N;i++) b[OFF+i]=cursol[i]; recompute(); }
    if(E<bestE){ saveresult(); sinceimp=0; fprintf(stderr,"it=%ld bestE=%lld t=%.1f\n",iters,bestE,(double)(clock()-start)/CLOCKS_PER_SEC); }
    if(sinceimp>2000){ randomInit(); recompute(); localopt(); if(E<curE){curE=E; for(int i=1;i<=N;i++) cursol[i]=b[OFF+i];} if(E<bestE) saveresult(); sinceimp=0; }
  }
  for(int i=1;i<=N;i++) b[OFF+i]=bestb[i];
  E=bestE; saveresult();
  printf("BEST %lld merit %.4f ils=%ld rate=%.0f/s\n",bestE,(double)N*N/(2.0*bestE),iters,(double)iters/((double)(clock()-start)/CLOCKS_PER_SEC));
  return 0;
}
