#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N1 179
static unsigned long long rs=123456789ULL;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }
static inline double rnd01(void){ return (double)(nx()>>11)*(1.0/9007199254740992.0); }
static int A1[N1],C1[N1]; static long long E1;
static long long evalE(int*arr,int n){ long long e=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i<n-k;i++)c+=arr[i]*arr[i+k];e+=(long long)c*c;} return e;}
static inline long long flipg(int*arr,int*Cc,int n,int j){ long long d=0;int aj=arr[j];
 for(int k=1;k<n;k++){int s=0; if(j-k>=0)s+=arr[j-k]; if(j+k<n)s+=arr[j+k]; int dc=-2*aj*s; d+=2LL*Cc[k]*dc+(long long)dc*dc; Cc[k]+=dc;} arr[j]=-aj; return d;}
int main(int argc,char**argv){
 double T0=atof(argv[1]),Tf=atof(argv[2]); long iters=atol(argv[3]);
 for(int p=0;p<=89;p++) A1[p]=(nx()&1)?1:-1;
 for(int p=0;p<=89;p++){ if(p<89) A1[178-p]=((p+1)&1)?-A1[p]:A1[p]; }
 E1=evalE(A1,N1); for(int k=1;k<N1;k++){int c=0;for(int i=0;i<N1-k;i++)c+=A1[i]*A1[i+k];C1[k]=c;}
 printf("init E1=%lld\n",E1);
 double lr=log(Tf/T0);
 for(long it=0;it<iters;it++){
   double T=T0*exp(lr*(double)it/(double)iters);
   int p=(int)(r32()%90);
   long long d=flipg(A1,C1,N1,p); if(p<89) d+=flipg(A1,C1,N1,178-p);
   int keep; if(d<=0) keep=1; else keep=(rnd01()<exp(-(double)d/T));
   if(keep) E1+=d; else { flipg(A1,C1,N1,p); if(p<89) flipg(A1,C1,N1,178-p); }
   if((it+1)%(iters/10)==0) printf("it %ld E1=%lld true=%lld\n",it+1,E1,evalE(A1,N1));
 }
 printf("final E1=%lld true=%lld\n",E1,evalE(A1,N1));
 return 0;
}
