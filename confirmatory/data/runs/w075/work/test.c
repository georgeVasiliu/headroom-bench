#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifndef N
#define N 60
#endif
static int a[N], b[3*N], C[N], dkbuf[N];
static int E;
static uint64_t rs=123456789ULL;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); } return -4*acc; }
static inline int delta_store(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); } return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dkbuf[k]; E+=d; }
int main(){
  for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  sync_b(); compute(); printf("E0=%d\n",E);
  int bad=0;
  for(int it=0;it<200000;it++){
    int j=ri(N); int d=delta_store(j); int old=E; applyflip(j,d);
    if((it%997)==0){ int inc=E; compute(); if(E!=inc){ bad++; if(bad<4) printf("drift at %d: inc %d true %d\n",it,inc,E);} }
  }
  printf("Einc=%d\n",E); compute(); printf("Etrue=%d bad=%d\n",E,bad);
  return 0;
}
