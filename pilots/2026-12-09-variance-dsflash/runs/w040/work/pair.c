#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int Ld[N+1], off[N+1];
static int Sarr[6000], Suf[6000];
static signed char x[N+1];
static int divs[N+1][30], ndiv[N+1];
static int gcdv[N+1][N+1];
static long long E;
static long long delta[N+1];
static unsigned long long rs;
static inline double urand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (double)(rs>>11)*(1.0/9007199254740992.0); }
static void init(void){ int o=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=o; o+=Ld[d]+2; }
  for(int p=1;p<=N;p++){ ndiv[p]=0; for(int d=1;d<=p;d++) if(p%d==0) divs[p][ndiv[p]++]=d; }
  for(int p=1;p<=N;p++) for(int q=1;q<=N;q++){ int a=p,b=q; while(b){int t=a%b;a=b;b=t;} gcdv[p][q]=a; }
}
static long long computeE(void){ long long tot=0;
  for(int d=1;d<=N;d++){ int t=0,b=off[d],L=Ld[d];
    for(int i=1;i<=L;i++){ t+=x[d*i]; Sarr[b+i]=t; tot+=(long long)t*t; }
    int s=0; for(int i=L;i>=1;i--){ s+=Sarr[b+i]; Suf[b+i]=s; } }
  return tot;
}
static inline long long flipdelta(int p){ long long dl=0; int xp=x[p];
  for(int k=0;k<ndiv[p];k++){ int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    dl += -4LL*xp*Suf[b+i] + 4LL*(L-i+1); }
  return dl;
}
static void doflip(int p){ int xp=x[p];
  for(int k=0;k<ndiv[p];k++){ int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    int c=-2*xp;
    for(int m=i;m<=L;m++){ Sarr[b+m]+=c; Suf[b+m]+=c*(L-m+1); }
    int cc=c*(L-i+1); for(int m=1;m<i;m++) Suf[b+m]+=cc; }
  x[p]=-xp;
}
static long long paircross(int p,int q){ /* sum over d|gcd(p,q) of -8*(L-max+1) */
  int g=gcdv[p][q]; long long s=0;
  for(int k=0;k<ndiv[g];k++){ int d=divs[g][k]; int mx=(p>q?p:q)/d; s += (long long)(Ld[d]-mx+1); }
  return -8*s;
}
int main(int argc,char**argv){
  init();
  rs=(argc>1?strtoull(argv[1],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  const char*out=argc>2?argv[2]:"/work/pair.txt";
  const char*in=argc>3?argv[3]:NULL;
  double tlimit=argc>4?atof(argv[4]):10.0;
  int ok=0;
  if(in){ FILE*f=fopen(in,"r"); if(f){ int n=0,c; while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) x[++n]=(c=='+')?1:-1; } } fclose(f); ok=(n==N);} }
  if(!ok){ for(int i=1;i<=N;i++) x[i]=(i%2)?1:-1; }
  E=computeE();
  fprintf(stderr,"start E=%lld\n",E);
  clock_t t0=clock();
  long long npair=0,nsingle=0;
  int rounds=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    rounds++;
    for(int p=1;p<=N;p++) delta[p]=flipdelta(p);
    long long bd=0; int bp=-1,bq=-1;
    for(int p=1;p<=N;p++) if(delta[p]<bd){ bd=delta[p]; bp=p; bq=-1; }
    /* pair scan */
    for(int p=1;p<=N;p++){
      long long dp=delta[p];
      if(dp> -bd+200) { /* still need cross up to -8*650*... keep simple */ }
      for(int q=p+1;q<=N;q++){
        if(x[p]==x[q]) continue;
        long long t=dp+delta[q]+paircross(p,q);
        if(t<bd){ bd=t; bp=p; bq=q; }
      }
    }
    if(bp<0) break;
    if(bq<0){ E+=bd; doflip(bp); nsingle++; }
    else { E+=bd; doflip(bp); doflip(bq); npair++; }
    if(rounds%200==0){ long long r=computeE(); if(r!=E){ fprintf(stderr,"MISMATCH %lld %lld\n",E,r); E=r; } }
  }
  E=computeE();
  /* final single descent */
  int imp=1;
  while(imp){ imp=0; for(int p=1;p<=N;p++){ long long d=flipdelta(p); if(d<0){ E+=d; doflip(p); imp=1; } } }
  E=computeE();
  FILE*g=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  printf("pair-descent E=%lld pairs=%lld singles=%lld rounds=%d\n",E,npair,nsingle,rounds);
  return 0;
}
