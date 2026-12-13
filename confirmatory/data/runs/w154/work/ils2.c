#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(xr() % (unsigned long long)m); }
static inline double rd(void){ return (double)(xr() >> 11) * (1.0/9007199254740992.0); }

static void computeC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  C[0]=N;
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }

static inline int delta(int j){
  const int aj=a[j];
  const int m = j < (N-1-j) ? j : (N-1-j);
  const int K = j > (N-1-j) ? j : (N-1-j);
  const int *ap = a + j;
  int s=0;
  for(int k=1;k<=m;k++){ int v = ap[k] + ap[-k]; s += v*(v - aj*C[k]); }
  if(j <= N-1-j){ for(int k=m+1;k<=K;k++){ s += 1 - aj*ap[k]*C[k]; } }
  else          { for(int k=m+1;k<=K;k++){ s += 1 - aj*ap[-k]*C[k]; } }
  return 4*s;
}
static inline void doflip(int j){
  const int aj=a[j];
  const int m = j < (N-1-j) ? j : (N-1-j);
  const int K = j > (N-1-j) ? j : (N-1-j);
  const int *ap = a + j;
  for(int k=1;k<=m;k++){ int v=ap[k]+ap[-k]; C[k] += -2*aj*v; }
  if(j <= N-1-j){ for(int k=m+1;k<=K;k++){ C[k] += -2*aj*ap[k]; } }
  else          { for(int k=m+1;k<=K;k++){ C[k] += -2*aj*ap[-k]; } }
  a[j]=-aj;
}

static long long bestE; static int besta[N];
static void writeseq(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int order[N];
static void descend(void){
  for(;;){
    for(int i=N-1;i>0;i--){ int j=ri(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    int done=1;
    for(int q=0;q<N;q++){ int j=order[q]; int d=delta(j); if(d<0){ doflip(j); E+=d; done=0; break; } }
    if(done) break;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):12345ULL; if(!rs) rs=1;
  const char*outfn = argc>3?argv[3]:"best2.txt";
  const char*startfn = argc>4?argv[4]:NULL;

  clock_t t0=clock();
  bestE = 1LL<<60;
  for(int i=0;i<N;i++) order[i]=i;
  int cur_a[N], cur_C[N]; long long curE;

  /* initial */
  if(startfn){
    FILE*f=fopen(startfn,"r"); int i=0,ch;
    while(i<N && (ch=fgetc(f))!=EOF){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; }
    fclose(f);
  } else for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
  computeC(); E=energy(); descend();
  memcpy(cur_a,a,sizeof(a)); memcpy(cur_C,C,sizeof(C)); curE=E;
  bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn);

  long long steps=0, acc=0;
  int mmax=4, fails=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    memcpy(a,cur_a,sizeof(a)); memcpy(C,cur_C,sizeof(C)); E=curE;
    /* perturb */
    int m = 1 + ri(mmax);
    int type = ri(3);
    if(type==0){ /* random distinct bits */
      for(int i=0;i<m;i++){ int j=ri(N); doflip(j); }
    } else if(type==1){ /* contiguous block */
      int len = 2 + ri(2*m);
      if(len>N) len=N;
      int st = ri(N-len+1);
      for(int j=st;j<st+len;j++) doflip(j);
    } else { /* two blocks / scattered pairs */
      for(int i=0;i<m;i++){ int j=ri(N); doflip(j); }
      int len = 2 + ri(6); int st=ri(N-len+1);
      for(int j=st;j<st+len;j++) doflip(j);
    }
    E=energy();
    descend();
    steps++;
    if(E <= curE){
      memcpy(cur_a,a,sizeof(a)); memcpy(cur_C,C,sizeof(C)); curE=E;
      acc++; fails=0; if(mmax>3) mmax--;
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn); }
    } else {
      fails++;
      if(fails%25==0 && mmax<28) mmax++;
    }
    if(fails>30000){
      /* kick from best */
      memcpy(a,besta,sizeof(a)); computeC(); E=energy();
      int len = 10 + ri(20); int st=ri(N-len+1);
      for(int j=st;j<st+len;j++) doflip(j);
      E=energy(); descend();
      memcpy(cur_a,a,sizeof(a)); memcpy(cur_C,C,sizeof(C)); curE=E;
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn); }
      fails=0; mmax=4;
    }
  }
  writeseq(outfn);
  printf("best E=%lld score=%lld steps=%lld acc=%lld\n",bestE,15842000000LL/bestE,steps,acc);
  return 0;
}
