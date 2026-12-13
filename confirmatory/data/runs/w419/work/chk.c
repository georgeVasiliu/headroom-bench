#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define N 178
static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static int direct(void){int e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}return e;}
static void compute(void){ E=direct(); for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} for(int i=0;i<N;i++)A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
int main(){ for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; compute();
 for(int t=0;t<100000;t++){ int j=rnd()%N; int d1=direct(); int e0=E; doflip(j); if(E!=direct()){printf("MISMATCH at %d: inc=%d direct=%d\n",t,E,direct());return 1;} (void)d1;(void)e0;}
 printf("OK E=%d\n",E); return 0;}
