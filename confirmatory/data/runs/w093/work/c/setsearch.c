#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1],C[N+1][N+1];
static long long u[N+1],a[N+1];
static long long g[N+1];
static int inS[N+1],curS[N+1],bestS[N+1];
static int nd[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long energy(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i]; E+=t*t;} }
  return E;
}
int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  int rounds=argc>3?atoi(argv[3]):10;
  int maxsteps=argc>4?atoi(argv[4]):60;
  int nstarts=argc>5?atoi(argv[5]):N;
  int seed=argc>6?atoi(argv[6]):1;
  rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u);
  FILE*f=fopen(in,"r"); char buf[4096]; 
  int n=0; while(fgets(buf,sizeof buf,f)) for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ n++; if(n<=N) x[n]= *p=='+'?1:-1; }
  fclose(f);
  for(int d=1;d<=N;d++) nd[d]=N/d;
  memset(C,0,sizeof C);
  for(int d=1;d<=N;d++){
    int ndd=nd[d];
    for(int i=d;i<=N;i+=d){ int ii=i/d;
      for(int j=d;j<=N;j+=d){ int jj=j/d; int mx= ii>jj?ii:jj; C[i][j]+= ndd+1-mx; }
    }
  }
  long long E=energy();
  printf("start E=%lld\n",E);
  for(int r=0;r<rounds;r++){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)C[i][j]*x[j]; u[i]=s; a[i]=(long long)x[i]*u[i]; }
    long long bestdelta=0; int bestlen=0;
    for(int st=0; st<nstarts; st++){
      int s = nstarts==N? st+1 : 1+(int)(rnd64()%N);
      memset(inS,0,sizeof inS);
      inS[s]=1; int len=1; curS[0]=s;
      long long delta = -4*a[s] + 4*(long long)C[s][s];
      for(int i=1;i<=N;i++) g[i]=(long long)C[i][s]*x[i]*x[s];
      if(delta<bestdelta){ bestdelta=delta; bestlen=len; memcpy(bestS,curS,sizeof(int)*len); }
      for(int step=0;step<maxsteps;step++){
        int bj=0; long long binc=0;
        for(int j=1;j<=N;j++) if(!inS[j]){
          long long inc = -4*a[j] + 4*(long long)C[j][j] + 8*g[j];
          if(inc<0 && (bj==0||inc<binc)){ bj=j; binc=inc; }
        }
        if(!bj) break;
        delta+=binc; inS[bj]=1; curS[len++]=bj;
        for(int i=1;i<=N;i++) g[i]+=(long long)C[i][bj]*x[i]*x[bj];
        if(delta<bestdelta){ bestdelta=delta; bestlen=len; memcpy(bestS,curS,sizeof(int)*len); }
      }
    }
    if(bestdelta<0){
      for(int i=0;i<bestlen;i++) x[bestS[i]]=-x[bestS[i]];
      E=energy();
      printf("round %d: flipped %d, delta %lld -> E=%lld\n",r,bestlen,bestdelta,E);
      FILE*fo=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',fo); fputc('\n',fo); fclose(fo);
    } else { printf("round %d: no improving set (local opt) E=%lld\n",r,E); break; }
  }
  FILE*fo=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',fo); fputc('\n',fo); fclose(fo);
  return 0;
}
