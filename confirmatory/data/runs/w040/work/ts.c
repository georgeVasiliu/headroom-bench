#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int rc[N+1]; static int *ridx[N+1]; static int *rval[N+1];
static int x[N+1], g[N+1], dl[N+1], tabu[N+1], Aii[N+1];
static int bx[N+1];
long long E, bestE;
unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
void computeAll(){
  E=0; for(int i=1;i<=N;i++){ g[i]=0; }
  for(int i=1;i<=N;i++) for(int t=0;t<rc[i];t++){ int j=ridx[i][t]; g[i]+=rval[i][t]*x[j]; }
  for(int i=1;i<=N;i++) E += (long long)x[i]*g[i];
  for(int i=1;i<=N;i++) dl[i] = -4*x[i]*g[i] + 4*Aii[i];
}
int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10) : 88172645463325252ULL;
  if(!rs) rs=1;
  int tenureBase = argc>2? atoi(argv[2]) : 10;
  int tenureRange = argc>3? atoi(argv[3]) : 10;
  long long maxIter = argc>4? atoll(argv[4]) : 20000000LL;
  const char* initf = argc>5? argv[5] : "mult_best.txt";
  const char* outf = argc>6? argv[6] : "best.txt";
  for(int d=1;d<=N;d++){ int k=N/d;
    for(int ii=1;ii<=k;ii++) for(int jj=1;jj<=k;jj++){
      int i=ii*d, j=jj*d; int w=k-(ii>jj?ii:jj)+1;
      A[i][j]+=w;
    }
  }
  for(int i=1;i<=N;i++){ Aii[i]=A[i][i]; int c=0; for(int j=1;j<=N;j++) if(A[i][j]) c++; rc[i]=c;
    ridx[i]=malloc(sizeof(int)*c); rval[i]=malloc(sizeof(int)*c); c=0;
    for(int j=1;j<=N;j++) if(A[i][j]){ ridx[i][c]=j; rval[i][c]=A[i][j]; c++; }
  }
  // read init
  char buf[4096]; FILE*f=fopen(initf,"r"); int n=0;
  if(f){ while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++){ if(*p=='+'||*p=='-'){ n++; if(n<=N) x[n]= (*p=='+')?1:-1; } } } fclose(f); }
  while(n<N){ n++; x[n] = (rnd()&1)?1:-1; }
  computeAll();
  printf("init E=%lld\n",E); fflush(stdout);
  memcpy(bx,x,sizeof x); bestE=E; save(outf);
  long long noImp=0;
  int lastBest=0;
  for(long long it=1; it<=maxIter; it++){
    int bi=-1; long long bd=1LL<<60;
    for(int i=1;i<=N;i++){
      if(tabu[i]>=it) { if(E+dl[i] >= bestE) continue; }
      if(dl[i]<bd || (dl[i]==bd && (rnd()&1))){ bd=dl[i]; bi=i; }
    }
    if(bi<0){ // all tabu: pick random
      bi = 1 + (int)(rnd()%N); bd = dl[bi];
    }
    // apply flip bi
    E += bd;
    int s = -2*x[bi];
    x[bi] = -x[bi];
    int *ri=ridx[bi], *rv=rval[bi], c=rc[bi];
    for(int t=0;t<c;t++){ int j=ri[t]; g[j] += rv[t]*s; }
    for(int t=0;t<c;t++){ int j=ri[t]; dl[j] = -4*x[j]*g[j] + 4*Aii[j]; }
    tabu[bi] = it + tenureBase + (int)(rnd()%tenureRange);
    if(E<bestE){ bestE=E; memcpy(bx,x,sizeof x); save(outf); noImp=0; lastBest=(int)it;
      printf("it %lld best %lld\n",it,bestE); fflush(stdout);
    } else noImp++;
    if(noImp > 20000){
      // perturb
      int r = 3 + (int)(rnd()%20);
      for(int t=0;t<r;t++){ int i=1+(int)(rnd()%N);
        E += dl[i]; int s2=-2*x[i]; x[i]=-x[i];
        int *r2=ridx[i], *v2=rval[i], c2=rc[i];
        for(int q=0;q<c2;q++){ int j=r2[q]; g[j]+=v2[q]*s2; }
        for(int q=0;q<c2;q++){ int j=r2[q]; dl[j]=-4*x[j]*g[j]+4*Aii[j]; }
      }
      memset(tabu,0,sizeof tabu);
      noImp=0;
    }
  }
  printf("final best %lld\n",bestE);
  return 0;
}
