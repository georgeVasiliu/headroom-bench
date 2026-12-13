#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[N];
static int C[N];          /* C[1..N-1] */
static int AD[2*N];       /* AD[0..2N-2] */
static int R[N];
static long long E;
static int g(int i){ return (i>=0&&i<N)?a[i]:0; }
static void full(){
  int i,k,t,u;
  for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(t=0;t<=2*N-2;t++){int s=0;for(u=0;u<N;u++){int v=t-u;if(v>=0&&v<N)s+=a[u]*a[v];}AD[t]=s;}
  for(int j=0;j<N;j++){int s=0;for(k=1;k<N;k++)s+=C[k]*(g(j+k)+g(j-k));R[j]=s;}
  long long e=0;for(k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}
static long long bruteE(){int i,k;long long e=0;for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
int main(){
  srand(12345);
  for(int trial=0;trial<200;trial++){
    for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
    full();
    /* check deltaE_j formula */
    for(int j=0;j<N;j++){
      int G = 2*N + 2*AD[2*j] - 4;
      long long d = -4LL*a[j]*R[j] + 4LL*G;
      /* brute delta */
      int aj=a[j]; long long bd=0;
      for(int k=1;k<N;k++){int s=g(j+k)+g(j-k); int dc=-2*aj*s; bd += 2LL*C[k]*dc + (long long)dc*dc;}
      if(d!=bd){printf("DELTA MISMATCH trial %d j %d: %lld vs %lld\n",trial,j,d,bd);return 1;}
    }
    /* now apply a flip with the O(n) update and compare */
    int p=rand()%N; int ap=a[p];
    int dR[N];
    for(int j=0;j<N;j++){
      if(j==p) dR[j] = -4*ap*N - 4*ap*AD[2*p] + 8*ap;
      else { int s=abs(p-j);
        dR[j] = -6*ap*C[s] - 4*ap*AD[p+j] + 12*g(j) + 4*g(2*p-j); }
    }
    long long oldE=E; int oldC[N]; memcpy(oldC,C,sizeof(C));
    /* apply: R, then C, AD, a */
    for(int j=0;j<N;j++) R[j]+=dR[j];
    for(int k=1;k<N;k++) C[k] -= 2*ap*(g(p+k)+g(p-k));
    for(int t=0;t<=2*N-2;t++) if(t!=2*p) AD[t] -= 4*ap*g(t-p);
    a[p]=-ap;
    E=bruteE();
    /* recompute from scratch and compare R, C, AD */
    int R2[N],C2[N],AD2[2*N];
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C2[k]=c;}
    for(int t=0;t<=2*N-2;t++){int s=0;for(int u=0;u<N;u++){int v=t-u;if(v>=0&&v<N)s+=a[u]*a[v];}AD2[t]=s;}
    for(int j=0;j<N;j++){int s=0;for(int k=1;k<N;k++)s+=C2[k]*(g(j+k)+g(j-k));R2[j]=s;}
    for(int k=1;k<N;k++) if(C[k]!=C2[k]){printf("C MISMATCH k=%d %d %d\n",k,C[k],C2[k]);return 1;}
    for(int t=0;t<=2*N-2;t++) if(AD[t]!=AD2[t]){printf("AD MISMATCH t=%d %d %d\n",t,AD[t],AD2[t]);return 1;}
    for(int j=0;j<N;j++) if(R[j]!=R2[j]){printf("R MISMATCH j=%d %d %d\n",j,R[j],R2[j]);return 1;}
    /* also check E update via delta */
    if(E-oldE != (-4LL*ap*R2[p] + 4LL*(2*N+2*AD2[2*p]-4)) + 0) { /* not needed */ }
  }
  printf("ALL OK\n");return 0;
}
