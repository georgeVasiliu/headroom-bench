#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 650
#define MAXN (N+2)
static int Q[MAXN][MAXN];
static long long g[MAXN];
int main(){
  for(int d=1;d<=N;d++){int Nd=N/d;
    for(int a=1;a<=Nd;a++)for(int b=1;b<=Nd;b++){int mx=a>b?a:b;Q[a*d][b*d]+=Nd-mx;}}
  int cur[MAXN];
  FILE*f=fopen("/work/best.txt","r"); char buf[1000]; fgets(buf,1000,f); fclose(f);
  for(int n=1;n<=N;n++) cur[n]=buf[n-1]=='+'?1:-1;
  for(int n=1;n<=N;n++){long long s=0;for(int m=1;m<=N;m++)s+=(long long)Q[n][m]*cur[m];g[n]=s;}
  long long e=0;for(int n=1;n<=N;n++)e+=(long long)cur[n]*g[n];
  printf("E via quadform %lld\n",e);
  long long e2=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=cur[i];e2+=(long long)t*t;}}
  printf("E via direct %lld\n",e2);
  return 0;
}
