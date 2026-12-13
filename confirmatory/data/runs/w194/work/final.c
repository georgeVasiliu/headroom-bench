#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N],C[N],tabu[N],besta[N],bestE;
static int p[N],PC[N],D[N][N];
static unsigned long long rs;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static void writebest(const char*path){
  char b[N+2];for(int i=0;i<N;i++)b[i]=besta[i]>0?'+':'-';b[N]='\n';b[N+1]=0;
  FILE*f=fopen(path,"w");if(f){fputs(b,f);fclose(f);}}
static int calcC(int*x,int*XC){int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=x[i]*x[i+k];XC[k]=c;E+=c*c;}return E;}
static int pE(void){int E=0;for(int k=1;k<N;k++)E+=PC[k]*PC[k];return E;}
static int descent2p(void){ // returns 1 if any move applied
  int any=0;
  while(1){
    for(int i=0;i<N;i++){int ai=p[i];
      for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=p[i-k];if(i+k<N)t+=p[i+k];D[i][k]=-2*ai*t;}}
    int bi=-1,bj=-1,bd=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      int k0=j-i;int e0=4*p[i]*p[j];int d=0;
      for(int k=1;k<N;k++){int dk=D[i][k]+D[j][k];if(k==k0)dk+=e0;int nc=PC[k]+dk;d+=nc*nc-PC[k]*PC[k];}
      if(d<bd){bd=d;bi=i;bj=j;}
    }
    if(bi<0)break;
    any=1;
    int ai=p[bi],aj=p[bj];int k0=bj-bi;int e0=4*ai*aj;
    for(int k=1;k<N;k++){int t1=0;if(bi-k>=0)t1+=p[bi-k];if(bi+k<N)t1+=p[bi+k];
      int t2=0;if(bj-k>=0)t2+=p[bj-k];if(bj+k<N)t2+=p[bj+k];
      int dk=-2*ai*t1-2*aj*t2;if(k==k0)dk+=e0;PC[k]+=dk;}
    p[bi]=-ai;p[bj]=-aj;
  }
  return any;
}
static void descent1p(void){
  while(1){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){int ai=p[i],d=0;
      for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=p[i-k];if(i+k<N)t+=p[i+k];int dk=-2*ai*t;d+=2*PC[k]*dk+dk*dk;}
      if(d<bd){bd=d;bi=i;}}
    if(bi<0)break;
    int ai=p[bi];
    for(int k=1;k<N;k++){int t=0;if(bi-k>=0)t+=p[bi-k];if(bi+k<N)t+=p[bi+k];PC[k]+=-2*ai*t;}
    p[bi]=-ai;
  }
}
int main(int argc,char**argv){
  double tl=atof(argv[2]);const char*path=argv[3];
  int stag=atoi(argv[4]);
  rs=strtoull(argv[1],0,10)*6364136223846793005ULL+1442695040888963407ULL;if(!rs)rs=88172645463325252ULL;
  for(int i=0;i<10;i++)rnd();
  bestE=1<<30;
  double t0=clock()/CLOCKS_PER_SEC;long long steps=0;int runs=0,npol=0;(void)npol;
  int delta[N];
  while(1){
    if((double)clock()/CLOCKS_PER_SEC-t0>tl)break;
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    int E=calcC(a,C);
    for(int i=0;i<N;i++)tabu[i]=0;
    long long step=0,lastImp=0;
    while(1){step++;steps++;
      if((step&127)==0){if((double)clock()/CLOCKS_PER_SEC-t0>tl)break;}
      int bi=-1,bd=1<<30;
      for(int i=0;i<N;i++){int ai=a[i],d=0;
        for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;d+=2*C[k]*dk+dk*dk;}
        delta[i]=d;if(tabu[i]>step&&!(E+d<bestE))continue;if(d<bd){bd=d;bi=i;}}
      if(bi<0){bi=rnd()%N;bd=delta[bi];}
      int ai=a[bi];
      for(int k=1;k<N;k++){int t=0;if(bi-k>=0)t+=a[bi-k];if(bi+k<N)t+=a[bi+k];C[k]+=-2*ai*t;}
      a[bi]=-ai;E+=bd;tabu[bi]=step+8+rnd()%10;
      if(E<bestE){
        bestE=E;memcpy(besta,a,sizeof(a));writebest(path);lastImp=step;
        if(E>3300){if(step-lastImp>stag)break;else continue;}
        // polish
        memcpy(p,besta,sizeof(besta));calcC(p,PC);
        descent2p();descent1p();descent2p();descent1p();
        npol++;
        int E2=pE();
        if(E2<bestE){bestE=E2;memcpy(besta,p,sizeof(p));writebest(path);}
      }
      if(step-lastImp>stag)break;
    }
    runs++;
  }
  printf("best E=%d runs=%d steps=%lld pol=%d\n",bestE,runs,steps,npol);
  return 0;
}
