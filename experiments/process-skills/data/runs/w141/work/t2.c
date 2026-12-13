#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1];
static int *S; static int off[N+2]; static int Ld[N+2];
static int divs[N+2][26]; static int ndiv[N+2];
static long long E;
static int W[N+2][N+2];
static void build(){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]+1; }
  S=malloc(sizeof(int)*tot);
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
  for(int d=1;d<=N;d++){ for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){ int mx=a>b?a:b; W[a][b]+=Ld[d]+1-mx/d; } }
}
static void recompute(){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; int *s=S+off[d]; s[0]=0;
    for(int m=1;m<=Ld[d];m++){ t+=x[d*m]; s[m]=t; E+=(long long)t*t; } }
}
static inline long long deltaof(int p){
  int xp=x[p]; long long delta=0;
  for(int i=0;i<ndiv[p];i++){ int d=divs[p][i]; int k=p/d; int L=Ld[d]; int *s=S+off[d];
    int ts=0; for(int m=k;m<=L;m++) ts+=s[m];
    delta += -4LL*xp*ts + 4LL*(L-k+1); }
  return delta;
}
int main(){
  build();
  FILE*f=fopen("opt_best.txt","r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; } fclose(f);
  recompute(); printf("E=%lld\n",E);
  // verify W via energy formula
  long long chk=0; for(int a=1;a<=N;a++) for(int b=1;b<=N;b++) chk+=(long long)W[a][b]*x[a]*x[b];
  printf("chk=%lld\n",chk);
  static long long d1[N+2];
  for(int p=1;p<=N;p++) d1[p]=deltaof(p);
  long long best=0; int bp=0,bq=0; long long cnt=0;
  for(int p=1;p<=N;p++){ if(d1[p]<best){best=d1[p];bp=p;bq=0;} }
  printf("best1 %lld at %d\n",best,bp);
  for(int p=1;p<N;p++) for(int q=p+1;q<=N;q++){
    long long d=d1[p]+d1[q]+8LL*W[p][q]*x[p]*x[q];
    if(d<0) cnt++;
    if(d<best){best=d;bp=p;bq=q;}
  }
  printf("best2 %lld at %d,%d  improving pairs %lld\n",best,bp,bq,cnt);
  return 0;
}
