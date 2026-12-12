#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 512
static int n=13;
static short A[3*MAXN]; static int C[MAXN]; static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void computeAll(void){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=A[MAXN+i]*A[MAXN+i+k];C[k]=c;e+=(long long)c*c;}E=e;}
static int dA[MAXN];
static void scanAll(void){for(int j=0;j<n;j++){int s=0,q=0;const short*pl=A+MAXN+j;for(int k=1;k<n;k++){int t=pl[-k]+pl[k];s+=C[k]*t;q+=t*t;}dA[j]=4*(q-A[MAXN+j]*s);}}
static void flip(int j){int aj=A[MAXN+j];short*pl=A+MAXN+j;for(int k=1;k<n;k++)C[k]+=-2*aj*(pl[-k]+pl[k]);A[MAXN+j]=-aj;E+=dA[j];}
int main(){
  /* correctness test */
  for(int trial=0;trial<200;trial++){
    memset(A,0,sizeof A);
    for(int i=0;i<n;i++)A[MAXN+i]=(rnd()&1)?1:-1;
    computeAll(); long long Eref=E;
    for(int step=0;step<50;step++){
      scanAll();
      /* check every delta against brute force */
      for(int j=0;j<n;j++){
        long long Esave=E; int Csave[MAXN]; memcpy(Csave,C,sizeof C);
        /* brute */
        A[MAXN+j]=-A[MAXN+j];
        long long e=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=A[MAXN+i]*A[MAXN+i+k];e+=(long long)c*c;}
        A[MAXN+j]=-A[MAXN+j];
        if(e-E!=dA[j]){printf("MISMATCH j=%d delta=%d real=%lld\n",j,dA[j],e-E);return 1;}
      }
      int j=rnd()%n; flip(j); long long e=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=A[MAXN+i]*A[MAXN+i+k];e+=(long long)c*c;}
      if(e!=E){printf("E MISMATCH %lld vs %lld\n",E,e);return 1;}
    }
  }
  printf("delta math OK\n");
  return 0;
}
