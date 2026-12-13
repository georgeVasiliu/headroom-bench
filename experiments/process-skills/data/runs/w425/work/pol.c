#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int x[N+1], bx[N+1];
static int cj[N+1];
static long long T[N+1], dj[N+1];
static int divs[N+1][32], ndiv[N+1];
static int gtab[N+1][N+1];
static int mtab[N+1][N+1];
static long long E, bestE;
static const char*OUT=0;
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
static void polish(){ descend(); while(twoflip()); }
int main(int argc,char**argv){
  build();
  if(argc>2) OUT=argv[2];
  FILE*f=fopen(argv[1],"r");
  char buf[2048];
  bestE=1LL<<60;
  int r=0;
  while(fgets(buf,sizeof(buf),f)){
    int i=1;
    for(char*p=buf;*p&&i<=N;p++){ if(*p=='+')x[i++]=1; else if(*p=='-')x[i++]=-1; }
    if(i<=N) continue;
    initT(); polish();
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save("pol_best.txt");fprintf(stderr,"r %d best %lld\n",r,bestE);}
    if(OUT) {FILE*o=fopen(OUT,"a"); fprintf(o,"%lld ",E); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',o); fputc(10,o); fclose(o);}
    r++;
  }
  printf("%d %lld\n",r,bestE);
  return 0;
}
