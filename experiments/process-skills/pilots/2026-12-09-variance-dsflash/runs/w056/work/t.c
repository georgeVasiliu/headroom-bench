#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define PAD N
static int a[N],b[3*N],C[N],G[N],Hh[N],dl[N];
static long long E;
static void computeAll(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} E=0; for(int k=1;k<N;k++)E+=(long long)C[k]*C[k]; }
static void scanAll(void){ for(int i=0;i<N;i++){G[i]=0;Hh[i]=0;}
 for(int k=1;k<N;k++){int ck=C[k];const int*p1=b+PAD-k,*p2=b+PAD+k;
  for(int i=0;i<N;i++){int s=p1[i]+p2[i];G[i]+=ck*s;Hh[i]+=s*s;}}
 for(int i=0;i<N;i++)dl[i]=-4*a[i]*G[i]+4*Hh[i]; }
int main(){
  srand(5);
  for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
  memset(b,0,sizeof(b)); for(int i=0;i<N;i++)b[PAD+i]=a[i];
  computeAll(); scanAll();
  printf("E=%lld\n",E);
  int bad=0;
  for(int i=0;i<N;i++){
    long long E2;
    a[i]=-a[i]; { long long s=0; for(int k=1;k<N;k++){int c=0;for(int j=0;j+k<N;j++)c+=a[j]*a[j+k]; s+=(long long)c*c;} E2=s; } a[i]=-a[i];
    long long brute=E2-E;
    if(brute!=dl[i]){ bad++; if(bad<6) printf("i=%d dl=%d brute=%lld\n",i,dl[i],brute); }
  }
  printf("bad=%d\n",bad);
  return 0;
}
