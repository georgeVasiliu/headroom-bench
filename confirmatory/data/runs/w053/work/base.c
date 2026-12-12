#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
int x[N+1];
long long computeE(void){
  long long E=0;
  for(int d=1; d<=N; d++){
    int L=N/d; int s=0;
    for(int i=1;i<=L;i++){ s+=x[i*d]; E += (long long)s*s; }
  }
  return E;
}
void pr(const char*name){
  printf("%-14s E=%lld score=%lld\n",name,computeE(),1000000000LL/computeE());
}
int main(){
  // alternating
  for(int i=1;i<=N;i++) x[i] = (i&1)?1:-1; pr("alternating");
  // period 4
  for(int i=1;i<=N;i++) x[i] = ((i%4==1)||(i%4==2))?-1:1; pr("period4");
  // thue morse
  for(int i=1;i<=N;i++){ int b=__builtin_popcount(i); x[i] = (b&1)?-1:1; } pr("thuemorse");
  // liouville
  { int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    for(int i=1;i<=N;i++){ int c=0,t=i; while(t>1){ t/=spf[t]; c++; } x[i] = (c&1)?-1:1; }
    pr("liouville"); }
  // mobius-like: mu
  { int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    for(int i=1;i<=N;i++){ int c=0,t=i,sq=0; while(t>1){ int p=spf[t]; t/=p; c++; if(t%p==0){sq=1;break;} } x[i]= sq?1:((c&1)?-1:1); }
    pr("mobius(0->1)"); }
  // random avg
  srand(1); double tot=0;
  for(int t=0;t<200;t++){ for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1; tot+=computeE(); }
  printf("random avg E=%.0f\n", tot/200);
  return 0;
}
