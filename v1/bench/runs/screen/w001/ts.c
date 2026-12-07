
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 178
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static int b[3*N]; static int C[N];
static long energy(void){long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=b[N+i]*b[N+i+k];C[k]=c;E+=(long)c*c;}return E;}
long run(signed char*best,double secs,uint64_t seed,int stall,int tmin,int tmax,int pbest,long*steps_out){
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  memset(b,0,sizeof b);
  for(int i=0;i<N;i++)b[N+i]=best[i];
  long bestE=energy();
  clock_t t0=clock();long steps=0;long tabu[N];
  int first=1;
  for(;;){
    /* start */
    if(first){first=0;}
    else if((int)(rnd()%100)<pbest){for(int i=0;i<N;i++)b[N+i]=best[i];int nf=8+rnd()%40;for(int j=0;j<nf;j++){int i=rnd()%N;b[N+i]=-b[N+i];}}
    else {for(int i=0;i<N;i++)b[N+i]=(rnd()&1)?1:-1;}
    long E=energy();long epBest=E;long since=0;long it=0;
    for(int i=0;i<N;i++)tabu[i]=0;
    while(since<stall){
      if((steps&255)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs){*steps_out=steps;return bestE;}}
      steps++;it++;
      long bE=1L<<60;int bi=-1;int nt=0;
      for(int i=0;i<N;i++){
        int ai=-2*b[N+i];int*p=b+N+i;long e=0;
        for(int k=1;k<N;k++){int c=C[k]+ai*(p[k]+p[-k]);e+=c*c;}
        if(tabu[i]>it && e>=bestE && e>=epBest)continue;
        if(e<bE){bE=e;bi=i;nt=1;}
        else if(e==bE){nt++;if(rnd()%nt==0)bi=i;}
      }
      if(bi<0){since++;continue;}
      {int i=bi;int ai=-2*b[N+i];int*p=b+N+i;for(int k=1;k<N;k++)C[k]+=ai*(p[k]+p[-k]);b[N+i]=-b[N+i];}
      E=bE;tabu[bi]=it+tmin+rnd()%(tmax-tmin+1);
      if(E<epBest){epBest=E;since=0;}else since++;
      if(E<bestE){bestE=E;for(int i=0;i<N;i++)best[i]=b[N+i];}
    }
  }
}
