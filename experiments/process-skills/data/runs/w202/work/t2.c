#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[N+2],C[N+2],D[N+2];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; } }
static void applyFlip(int p){
    for(int k=1;k<=N-p;k++) C[k]-= 2*a[p]*a[p+k];
    for(int k=1;k<p;k++)     C[k]-= 2*a[p-k]*a[p];
    a[p]=-a[p];
}
int main(){
  for(int t=0;t<300;t++){
    for(int i=1;i<=N;i++) a[i]=ri(2)?1:-1;
    computeC();
    for(int x=1;x<=N;x++){ int s=0; for(int d=1;d<=x-1;d++) s+=a[x-d]*C[d]; for(int d=1;d<=N-x;d++) s+=a[x+d]*C[d]; D[x]=a[x]*s; }
    for(int tr=0;tr<30;tr++){
      int x=1+ri(N);
      long long pred=4LL*(N-1)-4LL*D[x];
      long long E0=energy(); applyFlip(x); long long E1=energy();
      int C2[N+2]; memcpy(C2,C,sizeof(C)); computeC();
      if(memcmp(C2,C,sizeof(C))){printf("C MISMATCH\n");return 1;}
      if(E1-E0!=pred){printf("DELTA MISMATCH %lld %lld\n",pred,E1-E0);return 1;}
      /* rebuild D */
      for(int y=1;y<=N;y++){ int s=0; for(int d=1;d<=y-1;d++) s+=a[y-d]*C[d]; for(int d=1;d<=N-y;d++) s+=a[y+d]*C[d]; D[y]=a[y]*s; }
    }
  }
  printf("OK\n");
}
