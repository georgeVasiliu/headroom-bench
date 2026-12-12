#include <stdio.h>
#include <stdlib.h>
#define N 20
int a[N],C[N]; long long E;
static void init(){for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static long long brute(){long long e=0;for(int k=1;k<N;k++){long long c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];e+=c*c;}return e;}
static long long dE(int i){long long d=0;int ai=a[i];for(int k=1;k<N;k++){int t=0;if(i+k<N)t+=a[i+k];if(i-k>=0)t+=a[i-k];int dk=-2*ai*t;d+=2LL*C[k]*dk+(long long)dk*dk;}return d;}
static void flip(int i){int ai=a[i];for(int k=1;k<N;k++){int t=0;if(i+k<N)t+=a[i+k];if(i-k>=0)t+=a[i-k];C[k]+=-2*ai*t;}a[i]=-ai;E=brute();}
int main(){srand(1);for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;init();
 printf("init E=%lld brute=%lld\n",E,brute());
 for(int t=0;t<100;t++){int i=rand()%N;long long d=dE(i);long long e0=brute();a[i]=-a[i];long long e1=brute();a[i]=-a[i];
   if(e1-e0!=d){printf("MISMATCH i=%d d=%lld real=%lld\n",i,d,e1-e0);return 1;}
   flip(i); if(E!=brute()){printf("flip bug\n");return 1;}}
 printf("all ok\n");}
