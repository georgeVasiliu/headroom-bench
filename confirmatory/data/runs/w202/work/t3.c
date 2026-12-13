#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[N+2],C[N+2],B[N+2];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; } }
static void computeB(void){ for(int p=1;p<=N;p++){ int s=0; int m=p-1<N-p?p-1:N-p; for(int k=1;k<=m;k++) s+=a[p-k]*a[p+k]; B[p]=s; } }
static void applyFlip(int q){
    int plo=(q+2)/2, phi=(q+N)/2;
    for(int p=plo;p<=phi;p++){ int r=2*p-q; if(r>=1&&r<=N&&r!=q) B[p]-=2*a[q]*a[r]; }
    for(int k=1;k<=N-q;k++) C[k]-= 2*a[q]*a[q+k];
    for(int k=1;k<q;k++)     C[k]-= 2*a[q-k]*a[q];
    a[q]=-a[q];
}
int main(){
  for(int t=0;t<200;t++){
    for(int i=1;i<=N;i++) a[i]=ri(2)?1:-1;
    computeC(); computeB();
    for(int tr=0;tr<40;tr++){
      int q=1+ri(N);
      long long E0=energy();
      int acc1=0, acc2=0;
      for(int k=1;k<N;k++){ int tt=0; if(q+k<=N) tt+=a[q+k]; if(q-k>=1) tt+=a[q-k]; tt*=a[q]; acc1+=tt*C[k]; acc2+=tt*tt; }
      long long pred=4LL*acc2-4LL*acc1;
      int s=0; for(int d=1;d<=q-1;d++) s+=a[q-d]*C[d]; for(int d=1;d<=N-q;d++) s+=a[q+d]*C[d];
      if((long long)a[q]*s!=acc1){printf("D MISMATCH\n");return 1;}
      if(4LL*((N-1)+2*B[q])-4LL*acc1 != pred){printf("B FORMULA MISMATCH %lld %lld\n",4LL*((N-1)+2*B[q])-4LL*acc1,pred);return 1;}
      applyFlip(q);
      long long E1=energy();
      int C2[N+2]; memcpy(C2,C,sizeof(C)); computeC();
      if(memcmp(C2,C,sizeof(C))){printf("C MISMATCH\n");return 1;}
      int B2[N+2]; memcpy(B2,B,sizeof(B)); computeB();
      if(memcmp(B2,B,sizeof(B))){printf("B MISMATCH\n");return 1;}
      if(E1-E0!=pred){printf("DELTA MISMATCH pred=%lld act=%lld\n",pred,E1-E0);return 1;}
    }
  }
  printf("OK\n");
}
