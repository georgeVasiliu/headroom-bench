#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 60
static int a[N+2], C[N], P[2*N+2];
static long long E;
static unsigned rs=7; static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int av(int i){ return (i>=1&&i<=N)?a[i]:0; }
static void full(void){
  E=0;
  for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
  for(int s=0;s<=2*N+1;s++){int p=0;for(int m=1;m<=N;m++){int t=s-m;if(t>=1&&t<=N)p+=a[m]*a[t];}P[s]=p;}
}
static int delta_full(int i){
  int s=0;
  for(int k=1;k<N;k++){int t=av(i+k)+av(i-k);int dc=-2*a[i]*t;s+=2*C[k]*dc+dc*dc;}
  return s;
}
int main(){
  for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  full();
  int d[N+2]; for(int i=1;i<=N;i++)d[i]=delta_full(i);
  for(int step=0;step<500;step++){
    int q=1+(int)(rnd()%N);
    int aq=a[q];
    int dC[N],dP[2*N+2];
    for(int k=1;k<N;k++) dC[k]=-2*aq*(av(q+k)+av(q-k));
    for(int s=0;s<=2*N+1;s++){ int t=s-q; dP[s]= (s==2*q)?0: (int)(-4*aq*av(t)); }
    /* predict new deltas for i != q */
    int nd[N+2]; nd[q]=0;
    for(int i=1;i<=N;i++){ if(i==q) continue;
      int dd = q-i; int ad = dd<0?-dd:dd;
      int t1 = 16*a[i]*aq*C[ad];
      int t2 = 8*a[i]*aq*P[q+i];
      int t3 = 8*a[i]*aq*dC[ad];
      int t4 = -16*aq*av(2*i-q);
      nd[i]= d[i] + t1+t2+t3+t4-24;
    }
    /* apply */
    for(int k=1;k<N;k++) C[k]+=dC[k];
    for(int s=0;s<=2*N+1;s++) P[s]+=dP[s];
    a[q]=-aq;
    full_check: ;
    /* verify C,P consistent with full() recompute */
    int Cc[N],Pc[2*N+2]; for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];Cc[k]=c;}
    for(int s=0;s<=2*N+1;s++){int p=0;for(int m=1;m<=N;m++){int t=s-m;if(t>=1&&t<=N)p+=a[m]*a[t];}Pc[s]=p;}
    for(int k=1;k<N;k++) if(Cc[k]!=C[k]){printf("C mismatch k=%d\n",k);return 1;}
    for(int s=0;s<=2*N+1;s++) if(Pc[s]!=P[s]){printf("P mismatch s=%d %d %d\n",s,P[s],Pc[s]);return 1;}
    for(int i=1;i<=N;i++){ int df=delta_full(i); if(i!=q){ if(nd[i]!=df){printf("delta mismatch i=%d q=%d pred=%d act=%d step=%d\n",i,q,nd[i],df,step);return 1;} } d[i]=df; }
  }
  printf("ALL OK\n");
  return 0;
}
