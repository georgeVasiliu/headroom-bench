#include <stdio.h>
#include <stdlib.h>
#define N 20
static int a[N+2],C[N],P[2*N+3];
static unsigned rs=7; static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int av(int i){return (i>=1&&i<=N)?a[i]:0;}
static void full(void){
  for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int s=0;s<=2*N+2;s++){int p=0;for(int m=1;m<=N;m++)p+=av(m)*av(s-m);P[s]=p;}
}
static long long Sfun(int i){ long long s=0; for(int k=1;k<N;k++) s+= (long long)C[k]*(av(i+k)+av(i-k)); return s;}
static long long Ufun(int i){ long long s=0; for(int k=1;k<N;k++){int t=av(i+k)+av(i-k); s+=t*t;} return s;}
static long long dfun(int i){ return -4LL*a[i]*Sfun(i)+4*Ufun(i); }
int main(){
  for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  full();
  int q=7, i=2;
  long long S0=Sfun(i),U0=Ufun(i),d0=dfun(i);
  int C0[N]; for(int k=1;k<N;k++)C0[k]=C[k];
  int P0[2*N+3]; for(int s=0;s<=2*N+2;s++)P0[s]=P[s];
  int aq=a[q];
  /* brute force S' and U' after flipping q */
  a[q]=-aq; long long S1=Sfun(i),U1=Ufun(i),d1=dfun(i); a[q]=aq;
  printf("i=%d q=%d  dS direct=%lld  dU direct=%lld  dd direct=%lld\n",i,q,S1-S0,U1-U0,d1-d0);
  int d_=q-i; if(d_<0)d_=-d_;
  long long fS = -6LL*aq*C0[d_] -4LL*aq*P0[q+i] -2LL*aq*(-2LL*aq*(av(q+d_)+av(q-d_)));
  printf("dS formula=%lld  dU formula=%lld\n", fS, -4LL*aq*av(2*i-q));
  printf("  pieces: C_d=%d P(q+i)=%d dC_d=%d a2i-q=%d\n",C0[d_],P0[q+i],-2*aq*(av(q+d_)+av(q-d_)),av(2*i-q));
  /* check sub-identity sum_k a_{q+k} a_{i-k} vs P(q+i) */
  long long t2=0; for(int k=1;k<N;k++) t2+=(long long)av(q+k)*av(i-k);
  printf("  sum a_{q+k}a_{i-k}=%lld  P(q+i)=%d\n",t2,P0[q+i]);
  long long t1=0; for(int k=1;k<N;k++) t1+=(long long)av(q+k)*av(i+k);
  printf("  sum a_{q+k}a_{i+k}=%lld  C_|q-i|=%d\n",t1,C0[d_]);
  return 0;
}
