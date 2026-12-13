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

static void computeC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  C[0]=N;
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }

static inline long long delta(int j){
  const int aj=a[j];
  const int m = j < (N-1-j) ? j : (N-1-j);
  const int K = j > (N-1-j) ? j : (N-1-j);
  const int *ap = a + j;
  long long s=0;
  for(int k=1;k<=m;k++){ int v = ap[k] + ap[-k]; s += (long long)v*(v - aj*C[k]); }
  if(j <= N-1-j){ for(int k=m+1;k<=K;k++){ s += 1 - (long long)aj*ap[k]*C[k]; } }
  else          { for(int k=m+1;k<=K;k++){ s += 1 - (long long)aj*ap[-k]*C[k]; } }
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
static inline int mir(int p){ return N-1-p; }
static inline long long delta_pair(int p){
  int q=mir(p); long long d1=delta(p); doflip(p); long long d2=delta(q); doflip(p); return d1+d2;
}

static long long bestE; static int besta[N];
static void writeseq(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):12345ULL; if(!rs) rs=1;
  const char*outfn = argc>3?argv[3]:"best.txt";
  long long L = argc>4?atoll(argv[4]):1000;
  int mode = argc>5?atoi(argv[5]):0;
  const char*startfn = argc>6?argv[6]:NULL;

  clock_t t0=clock();
  bestE = 1LL<<60;
  int nn = (mode==1)? N/2 : N;
  int *hist = malloc(sizeof(int)*L);
  if(!hist){printf("oom\n");return 1;}

  for(int restart=0;;restart++){
    if(startfn && restart==0){
      FILE*f=fopen(startfn,"r"); int i=0,ch;
      while(i<N && (ch=fgetc(f))!=EOF){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; }
      fclose(f);
    } else {
      for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
      if(mode==1) for(int p=0;p<nn;p++){ a[mir(p)] = (p%2==0)? a[p] : -a[p]; }
    }
    computeC(); E=energy();
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); }
    for(long long i=0;i<L;i++) hist[i]=(int)E;
    long long it=0;
    while(1){
      if((it & 1023)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) goto done;
      int j = ri(nn);
      long long d = (mode==1)? delta_pair(j) : delta(j);
      long long Ep = E + d;
      long long v = it % L;
      if(Ep <= E || Ep <= hist[v]){
        if(mode==1){ doflip(j); doflip(mir(j)); } else doflip(j);
        E = Ep;
        if(E < bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn); }
      }
      if(E < hist[v]) hist[v]=(int)E;
      it++;
    }
  }
done:
  writeseq(outfn);
  printf("mode=%d L=%lld best E=%lld score=%lld\n",mode,L,bestE,15842000000LL/bestE);
  return 0;
}
