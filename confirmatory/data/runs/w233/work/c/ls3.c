#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int n_d[N+2], off[N+2];
static int *Su; static int x[N+2], bx[N+2];
static int ndiv[N+2], divs[N+2][40];
static int dmark[N+2];
static long long E, best;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static void build(){
  for(int d=1;d<=N;d++) n_d[d]=N/d;
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+n_d[d]+1;
  Su=malloc(sizeof(int)*(off[N+1]+2));
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int k=d;k<=N;k+=d) divs[k][ndiv[k]++]=d;
  for(int i=0;i<=N+1;i++) dmark[i]=0;
}
static void setx(){
  E=0;
  for(int d=1;d<=N;d++){int *s=Su+off[d];int t=0;
    for(int m=1;m<=n_d[d];m++){t+=x[d*m]; s[m]=t;}
    int run=0;
    for(int m=n_d[d];m>=1;m--){run+=s[m]; s[m]=run;}
    for(int m=1;m<=n_d[d];m++){ /* recover S not needed */ }
  }
  // E from Suff: S(d,m)=Suff(d,m)-Suff(d,m+1)
  for(int d=1;d<=N;d++){int *s=Su+off[d];int nm=n_d[d];
    for(int m=1;m<=nm;m++){int v=s[m]-(m<nm?s[m+1]:0); E+=(long long)v*v;}}
}
static long long fullE(){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
static inline long long delta1(int k){
  int xk=x[k]; long long dl=0; int *dv=divs[k], nd=ndiv[k];
  for(int q=0;q<nd;q++){int d=dv[q];int j=k/d; dl += -4LL*xk*Su[off[d]+j] + 4*(n_d[d]-j+1);}
  return dl;
}
static void apply(int k){
  int xk=x[k]; long long dl=delta1(k); E+=dl;
  int *dv=divs[k], nd=ndiv[k];
  for(int q=0;q<nd;q++){int d=dv[q];int j=k/d;int nm=n_d[d];int *s=Su+off[d];
    int cst=2*xk;
    for(int i=1;i<=j && i<=nm;i++) s[i]-=cst*(nm-j+1);
    for(int i=j+1;i<=nm;i++) s[i]-=cst*(nm-i+1);
  }
  x[k]=-xk;
}
// exact pair delta
static long long pairdelta(int a,int b){
  if(a>b){int t=a;a=b;b=t;}
  int xa=x[a],xb=x[b];
  long long dl=0;
  for(int q=0;q<ndiv[a];q++){int d=divs[a][q]; if(b%d==0) continue; int j=a/d; dl+=-4LL*xa*Su[off[d]+j]+4*(n_d[d]-j+1);}
  for(int q=0;q<ndiv[b];q++){int d=divs[b][q]; if(a%d==0) continue; int j=b/d; dl+=-4LL*xb*Su[off[d]+j]+4*(n_d[d]-j+1);}
  // gcd divisors: iterate divisors of a that divide b
  for(int q=0;q<ndiv[a];q++){int d=divs[a][q]; if(b%d) continue; int ja=a/d,jb=b/d; int M=ja>jb?ja:jb; int nm=n_d[d];
    dl += -4LL*(xa+xb)*Su[off[d]+M] + (8+8*xa*xb)*(nm-M+1);}
  return dl;
}
static void writebest(const char*path){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int order[N+2];
static void shuffleorder(){for(int i=1;i<=N;i++)order[i]=i;for(int i=N;i>1;i--){int j=1+(int)(rnd()%(unsigned)i);int t=order[i];order[i]=order[j];order[j]=t;}}
static void descent(){
  for(;;){
    int bestk=-1; long long bd=0;
    shuffleorder();
    for(int oi=1;oi<=N;oi++){int k=order[oi];long long d=delta1(k); if(d<bd){bd=d;bestk=k;}}
    if(bestk<0) break;
    apply(bestk);
  }
}
static int pairstep(){
  long long bd=0; int ba=0,bb=0;
  for(int a=1;a<=N;a++){ if(x[a]>0){} for(int b=a+1;b<=N;b++){ long long d=pairdelta(a,b); if(d<bd){bd=d;ba=a;bb=b;} } }
  if(ba){ apply(ba); apply(bb); return 1;}
  return 0;
}
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  long long iters=argc>2?atoll(argv[2]):10000;
  int load=argc>3?atoi(argv[3]):0;
  double T=argc>4?atof(argv[4]):20.0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  build();
  if(load){FILE*f=fopen("/work/c/best650.txt","r");char c;int n=0;while((c=fgetc(f))!=EOF){if(c=='+'||c=='-'){x[++n]=c=='+'?1:-1;}}fclose(f);}
  else for(int i=1;i<=N;i++) x[i]=(rnd()>>33)&1?1:-1;
  setx(); if(fullE()!=E){printf("BUG init %lld %lld\n",E,fullE());return 1;}
  descent(); best=E; memcpy(bx,x,sizeof(x));
  printf("start after descent E=%lld\n",E); fflush(stdout);
  for(long long it=0; it<iters; it++){
    // perturb
    int r=2+(int)(rnd()%8);
    for(int t=0;t<r;t++){int k=1+(int)(rnd()%(unsigned)N); apply(k);}
    descent();
    while(pairstep()) descent();
    if(E<best){best=E;memcpy(bx,x,sizeof(x));writebest("/work/c/best650.txt");printf("it %lld E=%lld\n",it,E);fflush(stdout);}
    else if(E<best+ (long long)T && rndd()<0.5){ /* keep, drift */ }
    else {memcpy(x,bx,sizeof(x)); setx();}
  }
  memcpy(x,bx,sizeof(x)); setx();
  printf("FINAL %lld check %lld\n",E,fullE());
  writebest("/work/c/best650.txt");
  return 0;
}
