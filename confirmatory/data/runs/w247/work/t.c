#include <stdio.h>
#include <stdlib.h>
#define N 178
#define PN (3*N)
static signed char a[N]; static signed char P[PN]; static int C[N]; static long long Ecur;
static unsigned long long rs=12345;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static void init_C(void){ for(int i=0;i<N;i++)P[N+i]=a[i]; for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=(int)a[i]*a[i+k];C[k]=s;} Ecur=0;for(int k=1;k<N;k++)Ecur+=(long long)C[k]*C[k];}
static inline int dE_flip(int p){ int ap=a[p]; const signed char*b=P+N+p; int s=0; for(int k=1;k<N;k++){int dd=-2*ap*(int)(b[k]+b[-k]); s+=2*C[k]*dd+dd*dd;} return s;}
static inline void apply_flip(int p){ int ap=a[p]; const signed char*b=P+N+p; for(int k=1;k<N;k++){int dd=-2*ap*(int)(b[k]+b[-k]); C[k]+=dd;} a[p]=-ap; P[N+p]=-ap;}
int main(){
  for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;
  init_C();
  /* random walk test */
  for(int t=0;t<1000;t++){ int p=(int)(rnd64()%N); int d=dE_flip(p); apply_flip(p); Ecur+=d;
    long long e2=0; for(int k=1;k<N;k++){long long s=0;for(int i=0;i+k<N;i++)s+=(long long)a[i]*a[i+k]; e2+=s*s;}
    if(e2!=Ecur){printf("MISMATCH at t=%d\n",t);return 1;}
  }
  printf("walk ok E=%lld\n",Ecur);
  /* descent timing */
  long long steps=0; long long t0=0;
  for(;;){ int bp=-1,bg=0; for(int p=0;p<N;p++){int g=dE_flip(p); if(g<bg){bg=g;bp=p;}}
    if(bp<0)break; apply_flip(bp); Ecur+=bg; steps++; }
  printf("descent steps=%lld E=%lld\n",steps,Ecur);
  return 0;
}
