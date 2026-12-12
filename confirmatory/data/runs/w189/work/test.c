#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#ifndef N
#define N 12
#endif
static int a[N+1],C[N]; static long long E;
static unsigned long long rs=123456789ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void computeC(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static long long Efull(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
int main(){
  /* test general single flip delta */
  for(int t=0;t<200;t++){
    for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
    computeC();
    int i=1+rnd()%N;
    /* delta */
    int ai=a[i]; long long de=0; int kmax=(i-1>N-i)?i-1:N-i;
    for(int k=1;k<=kmax;k++){int s=0;if(i+k<=N)s+=a[i+k];if(k<i)s+=a[i-k];int d=-2*ai*s;int nv=C[k]+d;de+=(long long)nv*nv-(long long)C[k]*C[k];}
    a[i]=-ai; long long e2=Efull();
    if(E+de!=e2){printf("GEN FAIL\n");return 1;}
  }
  printf("gen ok\n");
  /* test skew pair delta */
  for(int t=0;t<200;t++){
    for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
    for(int i=1;i<=N/2;i++)a[N+1-i]=((i+1)&1)?a[i]:-a[i];
    computeC();
    int p=1+rnd()%(N/2); int i=p,j=N+1-p; int ai=a[i],aj=a[j];
    long long de=0;
    for(int k=1;k<N;k++){int s=0,tt;
      tt=i+k; if(tt<=N&&tt!=j)s+=ai*a[tt];
      tt=i-k; if(tt>=1&&tt!=j)s+=a[tt]*ai;
      tt=j+k; if(tt<=N)s+=aj*a[tt];
      tt=j-k; if(tt>=1&&tt!=i)s+=a[tt]*aj;
      int d=-2*s;int nv=C[k]+d;de+=(long long)nv*nv-(long long)C[k]*C[k];}
    a[i]=-ai;a[j]=-aj; long long e2=Efull();
    if(E+de!=e2){printf("SKEW FAIL\n");return 1;}
  }
  printf("skew ok\n");
  return 0;
}
