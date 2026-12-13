#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int n=N,a[N],c[N]; static long long E;
static inline double rnd01(void){return (double)rand()/((double)RAND_MAX+1.0);}
static inline int rndi(int m){return (int)(rnd01()*m);}
static void recompute(void){E=0;for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];c[k]=s;E+=(long long)s*s;}}
static long long d_of(int j){long long s=0;for(int k=1;k<n;k++){int x=0;if(j+k<n)x+=a[j+k];if(j-k>=0)x+=a[j-k];int d=-2*a[j]*x;s+=2LL*c[k]*d+(long long)d*d;}return s;}
static void ap(int j){int aj=a[j];for(int k=1;k<n;k++){int x=0;if(j+k<n)x+=a[j+k];if(j-k>=0)x+=a[j-k];c[k]+=-2*aj*x;}a[j]=-a[j];E=0;for(int k=1;k<n;k++)E+=(long long)c[k]*c[k];}
int main(int argc,char**argv){
    srand(argc>1?atoi(argv[1]):1);
    long long best=1LL<<60,sum=0; int cnt=0; long long totsteps=0;
    for(int r=0;r<200;r++){
        for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
        recompute();
        for(int st=0;st<100000;st++){
            long long bd=1LL<<60; int bj=-1,nt=0;
            for(int j=0;j<n;j++){long long d=d_of(j); if(d<bd){bd=d;bj=j;nt=1;} else if(d==bd){nt++; if(rndi(nt)==0)bj=j;}}
            if(bd>=0) break;
            ap(bj); totsteps++;
        }
        if(E<best)best=E; sum+=E; cnt++;
    }
    printf("steepest descent: best=%lld avg=%lld steps=%lld\n",best,sum/cnt,totsteps);
    return 0;
}
