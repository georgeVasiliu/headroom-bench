#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){
  rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}
static inline int ri(int m){ return (int)(xr() % (unsigned long long)m); }
static inline double rd(void){ return (double)(xr() >> 11) * (1.0/9007199254740992.0); }

static void computeC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  C[0]=N;
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }

static inline long long delta(int j){
  int aj=a[j];
  long long s=0;
  int kmax = j > (N-1-j) ? j : (N-1-j);
  for(int k=1;k<=kmax;k++){
    int v=0;
    if(j+k<N) v+=a[j+k];
    if(j-k>=0) v+=a[j-k];
    s += (long long)v*(v - aj*C[k]);
  }
  return 4*s;
}
static inline void doflip(int j){
  int aj=a[j];
  int kmax = j > (N-1-j) ? j : (N-1-j);
  for(int k=1;k<=kmax;k++){
    int v=0;
    if(j+k<N) v+=a[j+k];
    if(j-k>=0) v+=a[j-k];
    C[k] += -2*aj*v;
  }
  a[j]=-aj;
}

static long long bestE; static int besta[N];
static inline void savebest(void){ if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); } }
static void writeseq(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

/* ---------- skew-symmetric helper ---------- */
static inline int mirror(int p){ return N-1-p; }
static inline long long delta_pair(int p){
  int q=mirror(p);
  long long d1=delta(p);
  doflip(p);
  long long d2=delta(q);
  doflip(p);
  return d1+d2;
}
static inline void flip_pair(int p){ doflip(p); doflip(mirror(p)); }

static int mode; /* 0 unrestricted, 1 skew-symmetric */

static void descend(int *order){
  for(;;){
    int nn = (mode==1)? (N/2) : N;
    for(int i=nn-1;i>0;i--){ int j=ri(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    int done=1;
    for(int qq=0;qq<nn;qq++){
      int j=order[qq];
      long long d = (mode==1)? delta_pair(j) : delta(j);
      if(d<0){ if(mode==1) flip_pair(j); else doflip(j); E+=d; done=0; break; }
    }
    if(done) break;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 10.0;
  rs = argc>2 ? (unsigned long long)strtoull(argv[2],0,10) : 12345ULL;
  if(!rs) rs=1;
  const char* outfn = argc>3 ? argv[3] : "best.txt";
  mode = argc>4 ? atoi(argv[4]) : 0;
  double T = argc>5 ? atof(argv[5]) : 0.0;   /* acceptance temperature over local optima */
  const char* startfn = argc>6 ? argv[6] : NULL;

  clock_t t0=clock();
  bestE = 1LL<<60;
  int order[N]; for(int i=0;i<N;i++) order[i]=i;
  int nn = (mode==1)? (N/2) : N;

  int cur_a[N], cur_C[N]; long long curE;

  int restart=0;
  while(1){
    restart++;
    if(startfn && restart==1){
      FILE*f=fopen(startfn,"r"); int i=0,ch;
      while(i<N && (ch=fgetc(f))!=EOF){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; }
      fclose(f);
    } else {
      for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
      if(mode==1) for(int p=0;p<nn;p++){ if(a[p]!=((p%2==0)? a[mirror(p)] : -a[mirror(p)])) a[mirror(p)] = (p%2==0)? a[p] : -a[p]; }
    }
    computeC(); E=energy();
    descend(order); savebest();
    memcpy(cur_a,a,sizeof(a)); memcpy(cur_C,C,sizeof(C)); curE=E;
    int mmax=3, fails=0;
    while(1){
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
      /* perturb from cur */
      int m = 1 + ri(mmax);
      for(int i=0;i<m;i++){ int p=ri(nn); if(mode==1) flip_pair(p); else doflip(p); }
      E=energy();
      descend(order);
      savebest();
      int accept = 0;
      if(E < curE) accept=1;
      else if(T>0 && rd() < exp(-(double)(E-curE)/T)) accept=1;
      if(accept){ memcpy(cur_a,a,sizeof(a)); memcpy(cur_C,C,sizeof(C)); curE=E; fails=0; if(mmax>2) mmax--; }
      else {
        fails++;
        memcpy(a,cur_a,sizeof(a)); memcpy(C,cur_C,sizeof(C)); E=curE;
        if(fails%50==0 && mmax<16) mmax++;
      }
      if(fails>4000) break;
    }
    writeseq(outfn);
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
  }
  writeseq(outfn);
  printf("mode=%d T=%.2f best E = %lld  score = %lld  restarts=%d\n", mode,T,bestE,15842000000LL/bestE,restart);
  return 0;
}
