#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N],C[N],besta[N];
static int bestE;
static unsigned long long rs;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static inline double rndd(void){return (rnd()>>8)*(1.0/16777216.0);}
static void wr(const char*p){char b[N+2];for(int i=0;i<N;i++)b[i]=a[i]>0?'+':'-';b[N]='\n';b[N+1]=0;FILE*f=fopen(p,"w");if(f){fputs(b,f);fclose(f);}}
int main(int argc,char**argv){
  double T0=atof(argv[2]),T1=atof(argv[3]),tl=atof(argv[4]);const char*path=argv[5];
  double runT=atof(argv[6]);int mode=atoi(argv[7]);
  rs=strtoull(argv[1],0,10)*6364136223846793005ULL+1442695040888963407ULL;if(!rs)rs=88172645463325252ULL;
  for(int i=0;i<10;i++)rnd();
  bestE=1<<30;
  double t0=clock()/CLOCKS_PER_SEC;
  long long steps=0;int runs=0;
  while(1){
    double el=(double)clock()/CLOCKS_PER_SEC-t0; if(el>tl)break;
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wr(path);}
    double rs0=(double)clock()/CLOCKS_PER_SEC;
    long long st=0;double Tcur=T0;
    while(1){
      st++;steps++;
      if((st&127)==0){
        double e2=(double)clock()/CLOCKS_PER_SEC;
        if(e2-t0>tl)break;
        if(e2-rs0>runT)break;
        double frac=(e2-rs0)/runT; if(frac>1)frac=1;
        Tcur = (mode==0)? T0*pow(T1/T0,frac) : T0+(T1-T0)*frac;
      }
      double T=Tcur;
      int i=(int)(rnd()%N);
      int ai=a[i],d=0;
      for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;d+=2*C[k]*dk+dk*dk;}
      int acc;
      if(mode==0) acc = (d<=0) || (rndd()<exp(-(double)d/T));
      else acc = (d<=T);
      if(acc){
        a[i]=-ai;
        for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];C[k]+=-2*ai*t;}
        E+=d;
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wr(path);}
      }
    }
    runs++;
  }
  printf("best E=%d runs=%d steps=%lld\n",bestE,runs,steps);
  return 0;
}
