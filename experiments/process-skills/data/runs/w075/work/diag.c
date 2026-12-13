#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N], b[3*N], C[N], dkbuf[N], E;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void sync_b(void){ for(int i=0;i<3*N;i++) b[i]=0; for(int i=0;i<N;i++) b[N+i]=a[i]; }
static void compute(void){ int e=0; for(int k=1;k<N;k++){int c=0,lim=N-k; for(int i=0;i<lim;i++) c+=a[i]*a[i+k]; C[k]=c; e+=c*c;} E=e; }
static inline int delta_only(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); acc += t*(C[k]-t); } return -4*acc; }
static inline int delta_store(int j){ int aj=a[j]; const int *p=b+N+j; int acc=0;
  for(int k=1;k<N;k++){ int t=aj*(p[k]+p[-k]); dkbuf[k]=-2*t; acc += t*(C[k]-t); } return -4*acc; }
static inline void applyflip(int j,int d){ a[j]=-a[j]; b[N+j]=a[j]; for(int k=1;k<N;k++) C[k]+=dkbuf[k]; E+=d; }
static int cmp(const void*x,const void*y){ return *(const int*)x-*(const int*)y; }
int main(int argc,char**argv){
  int T=atoi(argv[1]); long sum=0; int mn=1<<30; int hist[20]={0};
  int histd[21]={0};
  for(int trial=0;trial<T;trial++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    sync_b(); compute();
    for(;;){ int bd=0,bj=-1; for(int j=0;j<N;j++){int d=delta_only(j); if(d<bd){bd=d;bj=j;}} if(bj<0)break; int d=delta_store(bj); applyflip(bj,d); }
    sum+=E; if(E<mn)mn=E; hist[E/1000>19?19:E/1000]++;
    if(trial<3){ int ds[N]; for(int j=0;j<N;j++) ds[j]=delta_only(j); qsort(ds,N,sizeof(int),cmp);
      printf("LO E=%d deltas: min %d  p10 %d  p50 %d  max %d  E+dmin=%d\n",E,ds[0],ds[N/10],ds[N/2],ds[N-1],E+ds[0]);
      for(int j=0;j<N;j++){int q=ds[j]/10; if(q<-10)q=-10; if(q>10)q=10; histd[q+10]++;} }
  }
  printf("mean LO E = %.1f  min %d\n",(double)sum/T,mn);
  for(int i=0;i<20;i++) if(hist[i]) printf("  E in [%d000,%d999]: %d\n",i,i,hist[i]);
  printf("delta hist (bin=10):"); for(int i=0;i<21;i++) if(histd[i]) printf(" %d:%d",(i-10)*10,histd[i]); printf("\n");
  return 0;
}
