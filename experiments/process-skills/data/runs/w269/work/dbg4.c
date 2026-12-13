#include <stdio.h>
#include <math.h>
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}
int main(){int n=60;double tau=1.4;double cdf[600];
 double Z=0;for(int k=1;k<=n;k++)Z+=pow((double)k,-tau);
 double acc=0;for(int k=1;k<=n;k++){acc+=pow((double)k,-tau)/Z;cdf[k]=acc;}
 int hist[600]={0};
 for(int t=0;t<200000;t++){double u=rndd();int k=1;while(k<n&&cdf[k]<u)k++;hist[k]++;}
 for(int k=1;k<=10;k++)printf("k=%d cnt=%d\n",k,hist[k]);
 printf("mean k = %d\n",0);
 printf("rndd sample: %f %f %f\n",rndd(),rndd(),rndd());
 return 0;}
