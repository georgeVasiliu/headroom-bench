#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 650
int x[N+1];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); char buf[4000]; 
  int n=0; int c;
  while((c=fgetc(f))!=EOF){ if(c=='+') x[++n]=1; else if(c=='-') x[++n]=-1; }
  long long E=0; 
  printf("per-d contributions (top 30):\n");
  long long per[N+1];
  for(int d=1;d<=N;d++){ int L=N/d,s=0; long long q=0; for(int i=1;i<=L;i++){ s+=x[i*d]; q+=(long long)s*s;} per[d]=q; E+=q; }
  printf("E=%lld\n",E);
  // top
  for(int r=0;r<30;r++){ long long bv=-1; int bd=-1; for(int d=1;d<=N;d++) if(per[d]>bv){bv=per[d];bd=d;} printf("d=%d L=%d Q=%lld\n",bd,N/bd,bv); per[bd]=-1; }
  // sequence pattern: print blocks of 32
  printf("seq:\n");
  for(int i=1;i<=N;i++){ putchar(x[i]>0?'+':'-'); if(i%65==0) putchar('\n'); }
  // prefix sums of x
  int s=0; printf("prefix sums:\n"); for(int i=1;i<=N;i++){ s+=x[i]; printf("%d ",s); if(i%25==0) printf("\n"); } printf("\n");
  // for d=2 subsequence prefix sums
  return 0;
}
