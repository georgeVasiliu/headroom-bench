#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[4096];
static long long powmod(long long b,long long e,long long m){long long r=1;b%=m;while(e){if(e&1)r=r*b%m;b=b*b%m;e>>=1;}return r;}
static int isp(int p){if(p<2)return 0;for(int i=2;(long long)i*i<=p;i++)if(p%i==0)return 0;return 1;}
static long long bestE=1LL<<60; static int bestseq[N]; static int bestp,bestr,bestv;
static long long Eof(int*win){
  long long E=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=win[i]*win[i+k];E+=(long long)c*c;}
  return E;
}
static void consider(int*src,int p,int r,int v){
  static int win[N];
  for(int i=0;i<N;i++) win[i]=src[(r+i)%p]*v;
  long long E=Eof(win);
  if(E<bestE){bestE=E;memcpy(bestseq,win,sizeof win);bestp=p;bestr=r;bestv=v;}
}
int main(int argc,char**argv){
  int P0=atoi(argv[1]),P1=atoi(argv[2]);
  for(int p=P0;p<=P1;p++){
    if(!isp(p))continue;
    for(int i=0;i<p;i++) a[i]= (i==0)?1:((powmod(i,(p-1)/2,p)==1)?1:-1);
    // alt variant b[i]=a[i]*(-1)^i : period lcm(p,2)=2p if p odd
    static int b[8192];
    for(int i=0;i<2*p;i++) b[i]=a[i%p]*((i&1)?-1:1);
    for(int r=0;r<p;r++){ consider(a,p,r,1); consider(a,p,r,-1); }
    for(int r=0;r<2*p;r++){ consider(b,2*p,r,1); consider(b,2*p,r,-1); }
    // reversed
    static int ra[4096]; for(int i=0;i<p;i++) ra[i]=a[(p-i)%p];
    for(int r=0;r<p;r++){ consider(ra,p,r,1); consider(ra,p,r,-1); }
  }
  printf("best E=%lld p=%d r=%d v=%d MF=%.4f\n",bestE,bestp,bestr,bestv,(double)N*N/(2.0*bestE));
  for(int i=0;i<N;i++) putchar(bestseq[i]>0?'+':'-'); putchar('\n');
  FILE*f=fopen("/work/w/scan_best.txt","w");
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
