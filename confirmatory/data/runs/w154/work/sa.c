#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N]; /* C[k] for k=1..N-1 ; C[0]=N */
static long long E;

static inline unsigned long long rnd_state = 88172645463325252ULL;
static inline unsigned long long xrand(void){
  rnd_state ^= rnd_state << 13; rnd_state ^= rnd_state >> 7; rnd_state ^= rnd_state << 17;
  return rnd_state;
}
static inline int rndint(int m){ return (int)(xrand() % (unsigned long long)m); }
static inline double rndd(void){ return (double)(xrand() >> 11) * (1.0/9007199254740992.0); }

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

static long long bestE;
static int besta[N];

static void savebest(long long e){
  if(e<bestE){ bestE=e; memcpy(besta,a,sizeof(a)); }
}

static void writeseq(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 10.0;
  rnd_state = argc>2 ? (unsigned long long)strtoull(argv[2],0,10) : 12345ULL;
  if(rnd_state==0) rnd_state=1;
  const char* outfn = argc>3 ? argv[3] : "best.txt";
  /* optional start file */
  const char* startfn = argc>4 ? argv[4] : NULL;
  clock_t t0=clock();
  bestE = 1LL<<60;

  int order[N];
  for(int i=0;i<N;i++) order[i]=i;

  int restart=0;
  while(1){
    restart++;
    /* init */
    if(startfn && restart==1){
      FILE*f=fopen(startfn,"r"); int i=0; int ch;
      while(i<N && (ch=fgetc(f))!=EOF){ if(ch=='+') a[i++]=1; else if(ch=='-') a[i++]=-1; }
      fclose(f);
    } else {
      for(int i=0;i<N;i++) a[i] = (xrand()&1)?1:-1;
    }
    computeC(); E = energy();
    savebest(E);

    int perturb = 2;
    while(1){
      /* descent: first improvement with random order, repeated */
      int improved=1;
      while(improved){
        improved=0;
        /* shuffle */
        for(int i=N-1;i>0;i--){ int j=rndint(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
        for(int q=0;q<N;q++){
          int j=order[q];
          long long d=delta(j);
          if(d<0){ doflip(j); E+=d; improved=1; break; }
        }
      }
      savebest(E);
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
      /* perturbation */
      int m = 1 + rndint(perturb);
      for(int i=0;i<m;i++){ int j=rndint(N); doflip(j); }
      E = energy();
      if(E < bestE){ perturb = 2; } /* good */
      /* occasional restart */
      if(rndd()<0.0) break;
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    }
    writeseq(outfn);
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
  }
  writeseq(outfn);
  printf("best E = %lld  score = %lld  restarts=%d\n", bestE, 15842000000LL/bestE, restart);
  return 0;
}
