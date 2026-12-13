#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define MSZ (3*N+8)
#define M (3*N)
static int pa[MSZ], pr[4*N+8], C[N], a[N];
static long long E, delta[N];
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static long long bruteE(int *v){ long long e=0; for(int k=1;k<N;k++){ long long c=0; for(int i=0;i<N-k;i++) c+=v[i]*v[i+k]; e+=c*c;} return e;}
static void init_from(int *v){
  memset(pa,0,sizeof(pa)); memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){ a[i]=v[i]; pa[N+i]=v[i]; pr[M-(N+i)]=v[i]; }
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static void compute_deltas(void){
  for(int j=0;j<N;j++){
    int c=N+j;
    const int *x=pr+(M-c+1), *y=pa+(c+1), *cc=C+1;
    int t=0; for(int k=0;k<N-1;k++) t+=(x[k]+y[k])*cc[k];
    int m1=(j<N-1-j)?j:N-1-j; int one=2*j-(N-1); if(one<0)one=-one;
    delta[j]=-4LL*pa[c]*t+4*(4*m1+one);
  }
}
int main(){
  int v[N];
  for(int trial=0;trial<3;trial++){
    for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
    init_from(v);
    printf("E=%lld brute=%lld\n",E,bruteE(a));
    compute_deltas();
    for(int j=0;j<N;j++){
      int w[N]; memcpy(w,a,sizeof(w)); w[j]=-w[j];
      long long be=bruteE(w);
      if(be-E!=delta[j]) printf("MISMATCH j=%d delta=%lld actual=%lld\n",j,delta[j],be-E);
    }
    printf("trial %d done\n",trial);
  }
  return 0;
}
