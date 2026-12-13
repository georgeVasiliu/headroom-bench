#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define N 178
static int a[N],C[N],tabu[N];static unsigned long long rs;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
int main(int argc,char**argv){int tenure=atoi(argv[1]);rs=atoi(argv[2])*2654435761ULL+12345;for(int i=0;i<10;i++)rnd();
 for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
 int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
 printf("start E=%d\n",E);
 int delta[N];long long step=0;double t0=clock()/CLOCKS_PER_SEC;
 while(1){step++;
  int bi=-1,bd=1<<30;
  for(int i=0;i<N;i++){int ai=a[i],d=0;
   for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;d+=2*C[k]*dk+dk*dk;}
   delta[i]=d;if(tabu[i]>step)continue;if(d<bd){bd=d;bi=i;}}
  if(bi<0){bi=rnd()%N;bd=delta[bi];}
  int ai=a[bi];a[bi]=-ai;
  for(int k=1;k<N;k++){int t=0;if(bi-k>=0)t+=a[bi-k];if(bi+k<N)t+=a[bi+k];C[k]+=-2*ai*t;}
  E+=bd;tabu[bi]=step+tenure;
  if(step==100||step==1000||step==10000||step==100000||step==300000||step==1000000)
    printf("step %lld E=%d t=%.1f\n",step,E,clock()/CLOCKS_PER_SEC-t0);
  if(step>=1000000)break;}
 return 0;}
