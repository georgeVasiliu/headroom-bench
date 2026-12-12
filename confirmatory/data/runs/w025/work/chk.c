#include <stdio.h>
#include <stdlib.h>
#define N 178
#define C4 (4*(N-1))
static signed char a[N]; static int C[N]; static long long E;
static unsigned long long rs=12345;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void compute_all(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static void deltas(long long *de){
  for(int i=0;i<N;i++){
    int L=i<N-1-i?i:N-1-i; int r=0,s=0;
    for(int m=1;m<=L;m++){int am=a[i+m],bm=a[i-m]; r+=C[m]*(am+bm); s+=am*bm;}
    for(int m=L+1;m<=i;m++) r+=C[m]*a[i-m];
    for(int m=L+1;m<=N-1-i;m++) r+=C[m]*a[i+m];
    de[i]=(long long)(-4*a[i]*r+8*s)+C4;
  }
}
int main(){
  long long de[N]; int bad=0;
  for(int trial=0;trial<20;trial++){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    compute_all();
    /* random flips to make C interesting */
    for(int q=0;q<40;q++){int p=(int)(xr()%N); a[p]=-a[p];} compute_all();
    deltas(de);
    long long E0=E;
    for(int i=0;i<N;i++){
      a[i]=-a[i]; compute_all(); long long act=E-E0; a[i]=-a[i]; compute_all();
      if(act!=de[i]){ if(bad<5) printf("MISMATCH i=%d de=%lld act=%lld\n",i,de[i],act); bad++; }
    }
  }
  printf("bad=%d\n",bad);
  return 0;
}
