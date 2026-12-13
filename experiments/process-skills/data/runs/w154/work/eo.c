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

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):12345ULL; if(!rs) rs=1;
  const char*outfn = argc>3?argv[3]:"best.txt";
  double tau = argc>4?atof(argv[4]):1.4;
  const char*startfn = argc>5?argv[5]:NULL;

  /* rank weights */
  double w[N+1], cum[N+2];
  for(int k=1;k<=N;k++) w[k]=pow((double)k,-tau);
  cum[0]=0; for(int k=1;k<=N;k++) cum[k]=cum[k-1]+w[k];
  double ctot=cum[N];

  clock_t t0=clock();
  bestE = 1LL<<60;

  int restart=0;
  while(1){
    restart++;
    if(startfn && restart==1){
      FILE*f=fopen(startfn,"r"); int i=0,ch;
      while(i<N && (ch=fgetc(f))!=EOF){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; }
      fclose(f);
    } else {
      for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    }
    computeC(); E=energy();
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn); }
    long long it=0;
    int d[N]; int idx[N];
    while(1){
      if((it&255)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) goto done;
      for(int j=0;j<N;j++){ d[j]=delta(j); idx[j]=j; }
      /* sort indices by d descending (worst first) : simple insertion sort on N=178 */
      for(int i=1;i<N;i++){ int v=idx[i], dv=d[v], j=i-1;
        while(j>=0 && d[idx[j]]<dv){ idx[j+1]=idx[j]; j--; }
        idx[j+1]=v; }
      double u=rd()*ctot;
      int lo=1,hi=N;
      while(lo<hi){ int mid=(lo+hi)>>1; if(cum[mid]<u) lo=mid+1; else hi=mid; }
      int pick=idx[lo-1];
      doflip(pick);
      E=energy();
      it++;
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writeseq(outfn); }
    }
  }
done:
  writeseq(outfn);
  printf("tau=%.2f best E=%lld score=%lld\n",tau,bestE,15842000000LL/bestE);
  return 0;
}
