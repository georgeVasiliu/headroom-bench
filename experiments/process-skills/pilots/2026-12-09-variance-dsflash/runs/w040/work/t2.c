#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int Ld[N+1], off[N+1];
static int Sarr[6000], Suf[6000];
static signed char x[N+1];
static int divs[N+1][40], ndiv[N+1];
static long long E;
static void init(void){ int o=0; for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=o;o+=Ld[d]+2;} for(int p=1;p<=N;p++){ndiv[p]=0;for(int d=1;d<=p;d++) if(p%d==0) divs[p][ndiv[p]++]=d;} }
static long long computeE(void){ long long tot=0; for(int d=1;d<=N;d++){int t=0,b=off[d],L=Ld[d]; for(int i=1;i<=L;i++){t+=x[d*i];Sarr[b+i]=t;tot+=(long long)t*t;} int s=0; for(int i=L;i>=1;i--){s+=Sarr[b+i];Suf[b+i]=s;} } return tot; }
static void doflip(int p){ int xp=x[p]; for(int k=0;k<ndiv[p];k++){int d=divs[p][k],i=p/d,b=off[d],L=Ld[d]; int c=-2*xp; for(int m=i;m<=L;m++){Sarr[b+m]+=c;Suf[b+m]+=c*(L-m+1);} int cc=c*(L-i+1); for(int m=1;m<i;m++) Suf[b+m]+=cc;} x[p]=-xp; }
int main(){ init(); for(int i=1;i<=N;i++) x[i]=(i%2)?1:-1; E=computeE();
 int p=460;
 long long before=E; doflip(p); long long after=computeE();
 printf("real delta=%lld\n",after-before);
 /* restore */
 for(int i=1;i<=N;i++) x[i]=(i%2)?1:-1; computeE();
 for(int k=0;k<ndiv[p];k++){int d=divs[p][k],i=p/d,b=off[d],L=Ld[d]; printf("d=%d i=%d L=%d Suf=%d terms=%d contrib=%lld\n",d,i,L,Suf[b+i],L-i+1,-4LL*x[p]*Suf[b+i]+4LL*(L-i+1));}
 /* check Sarr consistency after flip */
 doflip(p); int t, bad=0;
 for(int d=1;d<=N;d++){t=0; int b=off[d],L=Ld[d]; for(int i=1;i<=L;i++){t+=x[d*i]; if(Sarr[b+i]!=t) bad++;} }
 printf("bad Sarr=%d\n",bad);
 return 0; }
