#include <stdio.h>
#include <stdlib.h>
#define NN 178
int n=NN; signed char Abuf[3*NN+4]; signed char*pa=Abuf+NN; int C[NN+2]; long long E;
unsigned long long st=12345;
static inline unsigned long long xr(){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
static inline int rndn(int m){return (int)(xr()%(unsigned)m);}
long long recompute(){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=pa[i]*pa[i+k];if(c!=C[k])printf("MISMATCH k=%d C=%d real=%d\n",k,C[k],c);e+=(long long)c*c;}return e;}
int main(){
 for(int i=-NN;i<=2*NN;i++)pa[i]=0;
 for(int i=1;i<=n/2;i++){signed char v=(rndn(2)?1:-1);pa[i]=v;pa[n+1-i]=(i&1)?-v:v;}
 E=0;for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=pa[i]*pa[i+k];C[k]=c;E+=(long long)c*c;}
 printf("init E=%lld rec=%lld\n",E,recompute());
 for(int t=0;t<2000;t++){
   int p=1+rndn(n/2),m=n+1-p;
   long long d1=0,d2=0;
   {int ap=pa[p];const signed char*pp=pa+p;long long de=0;for(int k=1;k<n;k++){int d=(pp[-k]+pp[k])*ap;de+=(long long)d*(d-C[k]);}d1=4*de;
    const signed char*pp2=pa+p;for(int k=1;k<n;k++)C[k]-=2*((pp2[-k]+pp2[k])*ap);pa[p]=-ap;}
   {int ap=pa[m];const signed char*pp=pa+m;long long de=0;for(int k=1;k<n;k++){int d=(pp[-k]+pp[k])*ap;de+=(long long)d*(d-C[k]);}d2=4*de;
    const signed char*pp2=pa+m;for(int k=1;k<n;k++)C[k]-=2*((pp2[-k]+pp2[k])*ap);pa[m]=-ap;}
   E+=d1+d2;
   long long r=recompute();
   if(r!=E){printf("E MISMATCH t=%d E=%lld rec=%lld\n",t,E,r);return 1;}
   for(int k=1;k<n;k+=2) if(C[k]!=0){printf("odd nonzero k=%d\n",k);return 1;}
 }
 printf("OK skew E=%lld\n",E);
 return 0;
}
