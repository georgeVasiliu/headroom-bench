#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define NB (4*N+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*N]
static int R[2*N+2];   /* R[s+N] for s in [-N,N] */
static int U[2*N+2];   /* U[s] for s in [0,2N] */
static int RA[N+4];    /* RA[p] for p in 1..N */
static long E;
static int delta[N+4];

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static long directE(void){
  long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=A(i)*A(i+k); e+=(long)c*c; }
  return e;
}

static void rebuild(void){
  /* R */
  for(int s=-N;s<=N;s++){
    int v=0;
    for(int i=1;i<=N;i++){ int j=i+s; if(j>=1&&j<=N) v+=A(i)*A(j); }
    R[s+N]=v;
  }
  for(int s=0;s<=2*N;s++){
    int v=0;
    for(int i=1;i<=N;i++){ int j=s-i; if(j>=1&&j<=N) v+=A(i)*A(j); }
    U[s]=v;
  }
  for(int p=1;p<=N;p++){
    int v=0;
    for(int k=-N+1;k<=N-1;k++){ int j=p+k; if(j>=1&&j<=N) v+=R[k+N]*A(j); }
    RA[p]=v;
  }
  E=0;
  for(int k=1;k<N;k++) E+=(long)R[k+N]*R[k+N];
}

static void saveBest(const int*b, long e, const char*out){
  FILE*f=fopen(out,"w"); if(!f) return;
  for(int i=1;i<=N;i++) fputc(b[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  double tlimit=atof(argv[2]);
  const char*out=argv[3];
  int tb=argc>4?atoi(argv[4]):10;
  int tr=argc>5?atoi(argv[5]):10;
  long noimp=argc>6?atol(argv[6]):0;      /* 0 = no restart */
  int verify=argc>7?atoi(argv[7]):0;
  memset(abuf,0,sizeof abuf);
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();

  int bestA[N+2]; long bestE=1000000000L;
  FILE*fin=fopen(out,"r");
  if(fin){
    char buf[4096]; int n=0;
    if(fgets(buf,sizeof buf,fin)){
      for(char*p=buf;*p;p++){ if(*p=='+') bestA[++n]=1; else if(*p=='-') bestA[++n]=-1; }
    }
    fclose(fin);
    if(n==N){ for(int i=1;i<=N;i++)A(i)=bestA[i]; rebuild(); bestE=E;
      for(int i=1;i<=N;i++) bestA[i]=A(i); }
  }

  clock_t t0=clock();
  long totalIter=0;
  int tabu[N+2];
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
    for(int i=1;i<=N;i++) A(i)=(rnd(2))?1:-1;
    rebuild();
    for(int i=1;i<=N;i++) tabu[i]=0;
    long it=0,lastImp=0;
    while(1){
      /* compute deltas */
      for(int p=1;p<=N;p++){
        delta[p]=(int)(-4L*A(p)*(RA[p]-N*A(p)) + 704 + 4*U[2*p]);
      }
      if(verify){
        long e0=directE();
        if(e0!=E){ printf("E PRE MISMATCH %ld %ld\n",E,e0); return 1; }
        for(int p=1;p<=N;p++){
          A(p)=-A(p); long e1=directE(); A(p)=-A(p);
          if(e1-e0!=delta[p]){ printf("DELTA MISMATCH p=%d fast=%d slow=%ld\n",p,delta[p],e1-e0); return 1; }
        }
      }
      long bd=1L<<60; int bp=-1,ties=0;
      for(int p=1;p<=N;p++){
        if(tabu[p]>it && E+delta[p]>=bestE) continue;
        if(delta[p]<bd){ bd=delta[p]; bp=p; ties=1; }
        else if(delta[p]==bd){ ties++; if(rnd(ties)==0) bp=p; }
      }
      if(bp<0){ bp=1+rnd(N); bd=delta[bp]; }
      /* apply flip at q=bp */
      int q=bp, d=A(q);
      static int dRA[N+4];
      for(int p=1;p<=N;p++){ int v=-2*d*(U[p+q]+2*R[p-q+N])+4*A(p); if(p!=q) v+=4*(A(p)+A(2*q-p)); dRA[p]=v; }
      for(int k=-N+1;k<=N-1;k++){ if(k) R[k+N]+=-2*d*(A(q-k)+A(q+k)); }
      for(int s=2;s<=2*N;s++){ if(s!=2*q) U[s]+=-4*d*A(s-q); }
      for(int p=1;p<=N;p++) RA[p]+=dRA[p];
      A(q)=-d;
      E+=bd; it++; totalIter++;
      tabu[q]=(int)(it+tb+rnd(tr+1));
      if(verify){
        long de=directE();
        if(de!=E){ printf("E MISMATCH inc=%ld direct=%ld it=%ld\n",E,de,it); return 1; }
      }
      if(E<bestE){
        bestE=E; lastImp=it;
        for(int i=1;i<=N;i++) bestA[i]=A(i);
        saveBest(bestA,bestE,out);
        fprintf(stderr,"E=%ld it=%ld total=%ld t=%.1f\n",bestE,it,totalIter,(double)(clock()-t0)/CLOCKS_PER_SEC);
      }
      if(getenv("TRACE") && it>=25 && it<=45) fprintf(stderr,"it=%ld q=%d d=%ld E=%ld tabu_q=%d\n",it,bp,bd,E,tabu[bp]);
      if(getenv("TRACE") && (it%2000)==0) fprintf(stderr,"trace it=%ld E=%ld best=%ld\n",it,E,bestE);
      if(noimp && it-lastImp>noimp) break;
      if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
    }
  }
  fprintf(stderr,"BEST %ld totalIter=%ld\n",bestE,totalIter);
  printf("%ld\n",bestE);
  return 0;
}
