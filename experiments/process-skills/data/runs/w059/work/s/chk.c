#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int aa[3*N+8]; static int C[N]; static long long E;
static long long brute(int*a){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static void computeE(void){E=0;const int*a1=aa+N;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;}}
static void all_deltas(int*d){const int*p=aa+N;for(int j=0;j<N;j++)d[j]=0;
 for(int k=1;k<N;k++){const int ck=C[k];const int*pp=p+k,*pm=p-k;
  for(int j=0;j<N;j++){int dk=-2*p[j]*(pp[j]+pm[j]);d[j]+=2*ck*dk+dk*dk;}}}
static void doflip(int j){int*p=aa+N+j;int aj=p[0];long long d=0;
 for(int k=1;k<N;k++){int dk=-2*aj*(p[k]+p[-k]);d+=2LL*C[k]*dk+(long long)dk*dk;C[k]+=dk;}
 p[0]=-p[0];E+=d;}
int main(){
 srand(1); int D[N];
 for(int trial=0;trial<20;trial++){
  for(int i=0;i<N;i++) aa[N+i]=(rand()&1)?1:-1;
  computeE(); long long b=brute(aa+N);
  if(b!=E){printf("E mismatch %lld %lld\n",b,E);return 1;}
  all_deltas(D);
  /* check each delta by brute force */
  for(int j=0;j<N;j++){
    long long save=brute(aa+N);
    aa[N+j]=-aa[N+j]; long long b2=brute(aa+N); aa[N+j]=-aa[N+j];
    if(b2-save!=D[j]){printf("delta mismatch j=%d %lld vs %d\n",j,b2-save,D[j]);return 1;}
  }
  /* apply a flip and check E bookkeeping */
  int j=rand()%N; long long pred=E+D[j]; doflip(j);
  if(pred!=E){printf("apply mismatch %lld %lld\n",pred,E);return 1;}
  if(brute(aa+N)!=E){printf("post mismatch\n");return 1;}
 }
 printf("ALL OK\n"); return 0;
}
