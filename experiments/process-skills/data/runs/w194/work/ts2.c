#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N],C[N],tabu[N],besta[N];
static int bestE;
static unsigned long long rs;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static void wr(const char*p){char b[N+2];for(int i=0;i<N;i++)b[i]=a[i]>0?'+':'-';b[N]='\n';b[N+1]=0;FILE*f=fopen(p,"w");if(f){fputs(b,f);fclose(f);}}
int main(int argc,char**argv){
  int ten=atoi(argv[2]);int stag=atoi(argv[5]);int mode=atoi(argv[6]);
  double tl=atof(argv[3]);const char*path=argv[4];
  rs=strtoull(argv[1],0,10)*6364136223846793005ULL+1442695040888963407ULL;if(!rs)rs=88172645463325252ULL;
  for(int i=0;i<10;i++)rnd();
  bestE=1<<30;double t0=clock()/CLOCKS_PER_SEC;long long steps=0;int runs=0;
  int delta[N];int init[N];
  int have=0;
  while(1){
    if((double)clock()/CLOCKS_PER_SEC-t0>tl)break;
    int E;
    if(mode==1&&have){
      memcpy(a,besta,sizeof(a));
      int k=3+rnd()%15;
      for(int q=0;q<k;q++){int i=rnd()%N;a[i]=-a[i];}
    } else for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
    for(int i=0;i<N;i++)tabu[i]=0;
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wr(path);have=1;}
    long long step=0,lastImp=0;
    while(1){step++;steps++;
      if((step&255)==0){if((double)clock()/CLOCKS_PER_SEC-t0>tl)break;}
      int bi=-1,bd=1<<30;
      for(int i=0;i<N;i++){int ai=a[i],d=0;
        for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;d+=2*C[k]*dk+dk*dk;}
        delta[i]=d;if(tabu[i]>step&&!(E+d<bestE))continue;if(d<bd){bd=d;bi=i;}}
      if(bi<0){bi=rnd()%N;bd=delta[bi];}
      int ai=a[bi];a[bi]=-ai;
      for(int k=1;k<N;k++){int t=0;if(bi-k>=0)t+=a[bi-k];if(bi+k<N)t+=a[bi+k];C[k]+=-2*ai*t;}
      E+=bd;tabu[bi]=step+ten+rnd()%ten;
      if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));wr(path);have=1;lastImp=step;}
      if(step-lastImp>stag)break;
    }
    runs++;
  }
  printf("best E=%d runs=%d steps=%lld\n",bestE,runs,steps);
  return 0;
}
