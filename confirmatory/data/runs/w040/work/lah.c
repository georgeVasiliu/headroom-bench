#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int A[N+1][N+1];
static int rc[N+1]; static int *ridx[N+1]; static int *rval[N+1];
static int x[N+1], g[N+1], dl[N+1], Aii[N+1], bx[N+1];
static int tmp[N+1];
long long E, bestE;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)/9007199254740992.0; }

void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

void recompute_g(void){
  memset(g,0,sizeof(int)*(N+1));
  for(int d=1;d<=N;d++){
    int k=N/d,t=0;
    for(int m=1;m<=k;m++){ t+=x[m*d]; tmp[m]=t; }
    int suff=0;
    for(int m=k;m>=1;m--){ suff+=tmp[m]; g[m*d]+=suff; }
  }
  for(int i=1;i<=N;i++) dl[i]=-4*x[i]*g[i]+4*Aii[i];
}
void computeE(void){
  E=0;
  for(int d=1;d<=N;d++){ int k=N/d,t=0; for(int m=1;m<=k;m++){ t+=x[m*d]; E+=(long long)t*t; } }
}
void applySingle(int i){
  E+=dl[i]; int s=-2*x[i]; x[i]=-x[i];
  int *ri=ridx[i],*rv=rval[i],c=rc[i];
  for(int t=0;t<c;t++){ int j=ri[t]; g[j]+=rv[t]*s; }
  for(int t=0;t<c;t++){ int j=ri[t]; dl[j]=-4*x[j]*g[j]+4*Aii[j]; }
}
// compound: flip all i in S. S given by flag array sel[]
static int sel[N+1];
long long compoundDelta(){
  long long sd=0;
  for(int i=1;i<=N;i++) if(sel[i]) sd += -(long long)4*x[i]*g[i];
  long long Q=0;
  for(int d=1;d<=N;d++){ int k=N/d,t=0; for(int m=1;m<=k;m++){ int i=m*d; if(sel[i]) t+=x[i]; Q+=(long long)t*t; } }
  return sd+4*Q;
}
void applyCompound(long long dd){ E+=dd;
  for(int i=1;i<=N;i++) if(sel[i]) x[i]=-x[i];
  recompute_g();
}
int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10):12345; if(!rs)rs=1;
  int L = argc>2? atoi(argv[2]):20000;
  int K = argc>3? atoi(argv[3]):8;
  long long iters = argc>4? atoll(argv[4]):50000000LL;
  const char*initf = argc>5? argv[5]:"mult_best.txt";
  const char*outf = argc>6? argv[6]:"lb.txt";
  for(int d=1;d<=N;d++){ int k=N/d;
    for(int ii=1;ii<=k;ii++) for(int jj=1;jj<=k;jj++){ A[ii*d][jj*d]+=k-(ii>jj?ii:jj)+1; } }
  for(int i=1;i<=N;i++){ Aii[i]=A[i][i]; int c=0; for(int j=1;j<=N;j++) if(A[i][j])c++; rc[i]=c;
    ridx[i]=malloc(4*c); rval[i]=malloc(4*c); c=0;
    for(int j=1;j<=N;j++) if(A[i][j]){ ridx[i][c]=j; rval[i][c]=A[i][j]; c++; } }
  char buf[4096]; FILE*f=fopen(initf,"r"); int n=0;
  if(f){ while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ n++; if(n<=N) x[n]=(*p=='+')?1:-1; } } fclose(f);} 
  while(n<N){ n++; x[n]=(rnd()&1)?1:-1; }
  computeE(); long long chk=E; recompute_g(); computeE();
  fprintf(stderr,"init E=%lld (check %lld)\n",E,chk);
  bestE=E; memcpy(bx,x,sizeof x); save(outf);
  int *hist=malloc(4*(size_t)L); for(int i=0;i<L;i++) hist[i]=E;
  long long it=0;
  for(it=0; it<iters; it++){
    int r=rnd()%100;
    if(r<88){
      // single flip, best of K random
      int bi=-1; long long bd=1LL<<60;
      for(int t=0;t<K;t++){ int i=1+(int)(rnd()%N); if(dl[i]<bd){bd=dl[i];bi=i;} }
      long long ne=E+bd;
      int hv=hist[it%L];
      if(ne<=E || ne<=hv){ applySingle(bi); }
      if(E<hist[it%L]) hist[it%L]=(int)E;
      else hist[it%L]=(int)E;
    } else {
      // compound move
      memset(sel,0,sizeof sel);
      int typ = rnd()%2;
      if(typ==0){
        int q = 2 + (int)(rnd()%29);
        for(int i=q;i<=N;i+=q) sel[i]=1;
      } else {
        int d = 1 + (int)(rnd()%N); int k=N/d;
        int a = 1+(int)(rnd()%k); int b = 1+(int)(rnd()%k); if(a>b){int t2=a;a=b;b=t2;}
        for(int j=a;j<=b;j++) sel[j*d]=1;
      }
      long long dd=compoundDelta();
      long long ne=E+dd;
      if(ne<=E || ne<=hist[it%L]){ applyCompound(dd); }
      hist[it%L]=(int)E;
    }
    if(E<bestE){ bestE=E; memcpy(bx,x,sizeof x); save(outf);
      if(bestE%50==0) fprintf(stderr,"it %lld best %lld\n",it,bestE); }
  }
  printf("final %lld\n",bestE);
  return 0;
}
