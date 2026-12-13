#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define NN (3*N)
static int ap[NN]; static int rp[NN]; static int C[N]; static long long E;
static void setbit(int i,int v){ ap[N+i]=v; rp[N-i]=v; }
static void compute_all(void){int i,k;long long e=0;for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=ap[N+i]*ap[N+i+k];C[k]=c;e+=(long long)c*c;}E=e;}
static int eval_dE(int i){const int*p=ap+N+i,*q=rp+N-i;int s=-2*p[0];int a=0;int k;for(k=1;k<N;k++){int d=s*(p[k]+q[k]);a+=d*(2*C[k]+d);}return a;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int c,i=0; while((c=fgetc(f))!=EOF&&i<N){if(c=='+')setbit(i++,1);else if(c=='-')setbit(i++,-1);} fclose(f);
  compute_all(); printf("E=%lld\n",E);
  int d[N]; for(i=0;i<N;i++) d[i]=eval_dE(i);
  int mn=1<<30,mx=-(1<<30); long long sum=0; int neg=0,zero=0;
  for(i=0;i<N;i++){ if(d[i]<mn)mn=d[i]; if(d[i]>mx)mx=d[i]; sum+=d[i]; if(d[i]<0)neg++; if(d[i]==0)zero++; }
  printf("dE: min=%d max=%d mean=%.1f neg=%d zero=%d\n",mn,mx,(double)sum/N,neg,zero);
  /* distribution */
  int hist[13]={0}; for(i=0;i<N;i++){ int b=(d[i]+3000)/500; if(b<0)b=0; if(b>12)b=12; hist[b]++; }
  for(i=0;i<13;i++) if(hist[i]) printf("[%d..%d): %d\n", i*500-3000, (i+1)*500-3000, hist[i]);
  return 0;
}
