#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], bx[N+1], cx[N+1];
static int cj[N+1];
static long long T[N+1], dj[N+1];
static int divs[N+1][32], ndiv[N+1];
static int gtab[N+1][N+1];
static int mtab[N+1][N+1];
static long long E, bestE, curE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static void build(){
  for(int j=1;j<=N;j++){cj[j]=0;ndiv[j]=0;
    for(int d=1;d<=j;d++) if(j%d==0){divs[j][ndiv[j]++]=d; cj[j]+=N/d-j/d+1;}}
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int a=i,b=j;while(b){int t=a%b;a=b;b=t;}gtab[i][j]=a;}
  for(int g=1;g<=N;g++)for(int M=g;M<=N;M++){int s=0;for(int d=1;d<=g;d++)if(g%d==0)s+=N/d-M/d+1;mtab[g][M]=s;}
}
static void initT(){
  for(int j=0;j<=N;j++)T[j]=0;
  for(int d=1;d<=N;d++){
    int L=N/d; static long long U[700]; static int Sv[700];
    int t=0; for(int m=1;m<=L;m++){t+=x[m*d];Sv[m]=t;}
    long long suf=0; for(int m=L;m>=1;m--){suf+=Sv[m];U[m]=suf;}
    for(int k=1;k<=L;k++) T[k*d]+=U[k];
  }
  for(int j=1;j<=N;j++) dj[j]=4LL*cj[j]-4LL*x[j]*T[j];
  E=0;
  for(int d=1;d<=N;d++){int L=N/d,t=0;for(int m=1;m<=L;m++){t+=x[m*d];E+=(long long)t*t;}}
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void flipj(int j){
  int o=x[j]; E+=dj[j]; x[j]=-o; int s2=-2*o;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int L=N/d; int lo=j/d;
    int base=s2*(L-lo+1); int k;
    for(k=1;k<=lo;k++){ T[k*d]+=base; dj[k*d]=4LL*cj[k*d]-4LL*x[k*d]*T[k*d]; }
    int v=base;
    for(k=lo+1;k<=L;k++){ v-=s2; T[k*d]+=v; dj[k*d]=4LL*cj[k*d]-4LL*x[k*d]*T[k*d]; }
  }
}
static void descend(){ int f=1; while(f){f=0; for(int j=1;j<=N;j++){ if(dj[j]<0){flipj(j);f=1;} } } }
static int twoflip(){
  long long bd=0;int bj=0,bk=0;
  for(int j=1;j<=N;j++)for(int k=j+1;k<=N;k++){
    long long d=dj[j]+dj[k]+8LL*x[j]*x[k]*mtab[gtab[j][k]][k];
    if(d<bd){bd=d;bj=j;bk=k;}
  }
  if(bd<0){flipj(bj);flipj(bk);return 1;}
  return 0;
}
static void polish(){ descend(); while(twoflip()); descend(); }
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
int main(int argc,char**argv){
  build();
  const char*seed=argv[1];
  double tl=atof(argv[2]);
  if(argc>3) rs=strtoull(argv[3],0,10)*2654435761ULL+12345;
  for(int i=0;i<200;i++) rnd();
  FILE*f=fopen(seed,"r");int i=1,ch;
  while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){x[i++]=1;} else if(ch=='-'){x[i++]=-1;} }
  fclose(f);
  initT(); polish();
  bestE=E; memcpy(bx,x,sizeof(x)); save("ils_best.txt");
  fprintf(stderr,"seed %lld\n",bestE);
  double t0=now();
  long it=0;
  while(now()-t0<tl){
    it++;
    memcpy(x,bx,sizeof(x)); initT();
    int typ=rndi(4);
    int k;
    if(typ==0) k=2+rndi(6);
    else if(typ==1) k=4+rndi(16);
    else if(typ==2) k=8+rndi(40);
    else k=20+rndi(120);
    if(rndi(10)==0) k=1+rndi(300);
    for(int t=0;t<k;t++) flipj(rndi(N)+1);
    polish();
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save("ils_best.txt");fprintf(stderr,"it %ld best %lld\n",it,bestE);}
  }
  printf("%ld %lld\n",it,bestE);
  return 0;
}
