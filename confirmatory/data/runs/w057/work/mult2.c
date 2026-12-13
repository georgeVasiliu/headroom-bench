#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int spf[N+1], primes[200], np, pidx[N+1];
static signed char Ip[200][N+1];
static int w[N+1], chi[N+1], A[N+1], Bv[N+1], sgn[200];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static long long wdot3(int*a,int*b,int*c){long long s=0;for(int i=1;i<=N;i++)s+=(long long)a[i]*b[i]*c[i];return s;}
static long long wdot2(int*a,int*b){long long s=0;for(int i=1;i<=N;i++)s+=(long long)a[i]*b[i];return s;}
static void prep(int pi){ int*t=Ip[pi]; int c=0; for(int n=1;n<=N;n++){ c+=chi[n]*t[n]; Bv[n]=c; } }
static long long deltaFlip(int pi){ prep(pi); return -4*wdot3(w,A,Bv)+4*wdot3(w,Bv,Bv); }
static void applyFlip(int pi){
  prep(pi);
  E += -4*wdot3(w,A,Bv)+4*wdot3(w,Bv,Bv);
  int*t=Ip[pi];
  for(int n=1;n<=N;n++){ if(t[n]) chi[n]=-chi[n]; A[n]-=2*Bv[n]; }
  sgn[pi]=-sgn[pi];
}
static void rebuild2(){
  chi[1]=1;
  for(int n=2;n<=N;n++) chi[n]=chi[n/spf[n]]*sgn[pidx[spf[n]]];
  int c=0; for(int n=1;n<=N;n++){c+=chi[n];A[n]=c;}
  E=wdot2(w,A);
}
int main(int argc,char**argv){
  for(int i=0;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int p=2;p<=N;p++) if(spf[p]==p){ pidx[p]=np; primes[np]=p; np++; }
  for(int m=1;m<=N;m++) w[m]=N/m;
  for(int pi=0;pi<np;pi++){ int p=primes[pi]; for(int n=1;n<=N;n++){int v=0,t=n; while(t%p==0){v++;t/=p;} Ip[pi][n]=v&1;} }
  int seed=argc>1?atoi(argv[1]):1;
  long long iters=argc>2?atoll(argv[2]):100000;
  rs^=(unsigned long long)seed*2654435761ULL+999; for(int i=0;i<50;i++)xr();
  long long bestE=-1; int bestsgn[200];
  for(int pi=0;pi<np;pi++) sgn[pi]=1;
  rebuild2();
  for(long long it=0;it<iters;it++){
    int improved=1;
    while(improved){ improved=0; int bi=-1; long long bd=0;
      for(int pi=0;pi<np;pi++){ long long d=deltaFlip(pi); if(d<bd){bd=d;bi=pi;} }
      if(bi>=0){ applyFlip(bi); improved=1; }
    }
    if(bestE<0||E<bestE){ bestE=E; memcpy(bestsgn,sgn,sizeof sgn); printf("it %lld E=%lld\n",it,E); fflush(stdout);
      FILE*f=fopen("mult_best.txt","w"); for(int n=1;n<=N;n++) fputc(chi[n]>0?'+':'-',f); fputc('\n',f); fclose(f);
    }
    int k=1+(int)(xr()%6);
    for(int t=0;t<k;t++){ int pi=(int)(xr()%np); applyFlip(pi); }
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
