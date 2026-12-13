#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int S[N+1][N+1]; // S[d][m]
static int x[N+1];
static int divs[N+1][32], nd[N+1];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
long long computeE(){
  long long e=0;
  for(int d=1;d<=N;d++){int k=N/d; for(int m=1;m<=k;m++) e+=(long long)S[d][m]*S[d][m];}
  return e;
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1; if(!rs)rs=1;
  int noise = argc>2?atoi(argv[2]):0; // if >0, add random noise to tie-break/choices
  const char*outf=argc>3?argv[3]:"gr.txt";
  for(int d=1;d<=N;d++) for(int n=d;n<=N;n+=d) divs[n][nd[n]++]=d;
  memset(S,0,sizeof S);
  for(int n=1;n<=N;n++){
    long long g=0;
    for(int t=0;t<nd[n];t++){ int d=divs[n][t]; int m0=n/d; int k=N/d;
      for(int m=m0;m<=k;m++) g+=S[d][m];
    }
    int xn;
    if(g>0) xn=-1; else if(g<0) xn=1; else xn=(rnd()&1)?1:-1;
    if(noise){ long long r=(long long)(rnd()%(2*noise+1))-noise; if(g+r>0) xn=-1; else if(g+r<0) xn=1; }
    x[n]=xn;
    for(int t=0;t<nd[n];t++){ int d=divs[n][t]; int m0=n/d; int k=N/d;
      for(int m=m0;m<=k;m++) S[d][m]+=xn; }
  }
  long long e=computeE();
  printf("greedy noise=%d E=%lld\n",noise,e);
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
