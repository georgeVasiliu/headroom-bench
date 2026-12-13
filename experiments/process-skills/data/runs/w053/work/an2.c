#include <stdio.h>
#include <stdlib.h>
#define N 650
int x[N+1];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int c,n=0;
  while((c=fgetc(f))!=EOF){ if(c=='+') x[++n]=1; else if(c=='-') x[++n]=-1; }
  long long E=0; printf(" d    L     Q  ceil(L/2)  Q/L\n");
  for(int d=1;d<=N;d++){ int L=N/d,s=0; long long q=0; for(int i=1;i<=L;i++){ s+=x[i*d]; q+=(long long)s*s;} E+=q;
    if(d<=30) printf("%2d %4d %6lld %6d  %.2f\n",d,L,q,(L+1)/2,(double)q/L); }
  printf("E=%lld\n",E);
  // violations of x_{2m} = -x_m
  int viol=0; for(int m=1;2*m<=N;m++) if(x[2*m]!=-x[m]) viol++;
  printf("violations x_2m=-x_m: %d / 325\n",viol);
  // distribution of |S| for d=1
  int hist[20]; for(int i=0;i<20;i++)hist[i]=0;
  int s=0; for(int i=1;i<=N;i++){ s+=x[i]; int a=abs(s); if(a>19)a=19; hist[a]++; }
  printf("d=1 |S| hist:"); for(int i=0;i<10;i++) printf(" %d:%d",i,hist[i]); printf("\n");
  return 0;
}
