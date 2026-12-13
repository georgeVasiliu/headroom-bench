#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N], b[2*N+4], r[2*N+4], C[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd64()>>20)%(unsigned)m); }
static void rebuild(void){ for(int i=0;i<2*N+4;i++){b[i]=0;r[i]=0;} for(int i=0;i<N;i++){ b[i+1]=a[i]; r[N-i]=a[i]; } }
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} C[0]=0; return e; }
static inline long long de_flip(int p){ // p is 1-based index into b
  int s1=0,s2=0;
  const int *B=b+p, *R=r+(N+1-p);
  for(int k=1;k<N;k++){ int s=B[k]+R[k]; s1+=C[k]*s; s2+=s*s; }
  return -4LL*b[p]*s1 + 4LL*s2;
}
static inline void do_flip(int p){
  int ai=b[p];
  const int *B=b+p, *R=r+(N+1-p);
  for(int k=1;k<N;k++) C[k] += -2*ai*(B[k]+R[k]);
  b[p]=-ai; r[N+1-p]=-ai; a[p-1]=-ai;
}
static int best_a[N]; static long long bestE;
static void save(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=1;
  double TL = argc>2?atof(argv[2]):20.0;
  int L = argc>3?atoi(argv[3]):1000;
  int stall = argc>4?atoi(argv[4]):5000000;
  int pert = argc>5?atoi(argv[5]):8;
  static int H[2000001];
  bestE=1LL<<62;
  clock_t t0=clock();
  for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
  rebuild(); E=compute();
  if(L>2000000) L=2000000;
  for(int i=0;i<L;i++) H[i]=(int)E;
  long long it=0, lastImp=0;
  while(1){
    it++;
    int p = 1+rndint(N);
    long long d = de_flip(p);
    long long En = E + d;
    int v = H[it % L];
    if(En<=v || En<=E){ do_flip(p); E=En; }
    H[it % L] = (int)E;
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); lastImp=it;
      if(getenv("VERB")) fprintf(stderr,"it=%lld E=%lld F=%.4f\n",it,E,(double)N*N/(2.0*E));
      save("/work/best_lahc.txt");
    }
    if(it-lastImp>stall){
      // perturb: flip pert random bits
      for(int q=0;q<pert;q++){ int pp=1+rndint(N); do_flip(pp); }
      E=compute(); rebuild();
      for(int i=0;i<L;i++) H[i]=(int)E;
      lastImp=it;
    }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > TL) break;
  }
  save("/work/best_lahc.txt");
  printf("iters=%lld bestE=%lld F=%.4f\n",it,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
