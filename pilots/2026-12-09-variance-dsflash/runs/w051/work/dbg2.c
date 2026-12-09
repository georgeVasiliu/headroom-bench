#include <stdio.h>
#include <stdlib.h>
#define N 650
static int L[N+1], off[N+2];
static int S[4400], SS[4400];
static int x[N+1];
static int divs[N+1][32]; static int nd[N+1];
static long long E; static int total;
void init_tables(){ int o=0; for(int d=1;d<=N;d++){L[d]=N/d;off[d]=o;o+=L[d];} off[N+1]=o;total=o;
 for(int p=1;p<=N;p++)nd[p]=0; for(int d=1;d<=N;d++)for(int m=d;m<=N;m+=d)divs[m][nd[m]++]=d; }
long long fullE(){ long long e=0; for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];e+=(long long)s*s;}} return e;}
void build(){ for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];S[off[d]+m-1]=s;}int ss=0;for(int m=L[d];m>=1;m--){ss+=S[off[d]+m-1];SS[off[d]+m-1]=ss;}}
 E=0; for(int i=0;i<total;i++)E+=(long long)S[i]*S[i]; }
long long delta(int p){ long long t=0,cnt=0; for(int k=0;k<nd[p];k++){int d=divs[p][k];int m0=p/d;t+=SS[off[d]+m0-1];cnt+=L[d]-m0+1;} return 4*(cnt-(long long)x[p]*t); }
int main(){ init_tables(); srand(5); for(int i=1;i<=N;i++)x[i]=(rand()&1)?1:-1;
 for(int p=1;p<=650;p++){ build(); long long d=delta(p); long long before=fullE(); x[p]=-x[p]; long long after=fullE(); x[p]=-x[p];
   if(after-before!=d) printf("p=%d delta=%lld actual=%lld\n",p,d,after-before); }
 printf("done\n"); return 0; }
