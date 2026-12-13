#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define OFF N
static int a[N];static int aa[3*N+2];static int C[N];static long long E;
static void set_a(int i,int v){a[i]=v;aa[OFF+i]=v;}
static long long computeE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long long)c*c;}return e;}
static void doflip(int i){const int ai=a[i];const int *p=aa+OFF+i;for(int k=1;k<N;k++){int s=p[-k]+p[k];int d=-2*ai*s;E+=2*(long long)C[k]*d+(long long)d*d;C[k]+=d;}set_a(i,-ai);}
int main(){srand(1);for(int i=0;i<N;i++)set_a(i,(rand()&1)?1:-1);E=computeE();long long chk;
 for(int t=0;t<2000;t++){doflip(rand()%N);chk=computeE();if(chk!=E){printf("MISMATCH t=%d E=%lld chk=%lld\n",t,E,chk);return 1;}}
 printf("OK E=%lld\n",E);return 0;}
