#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N],C[N],C2[N],besta[N],D[N][N];
static int bestE;
static unsigned long long rs;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}

static void recompute(void){int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;C2[k]=c*c;E+=c*c;}
  (void)E;}
static int energy(void){int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];return E;}
static void applyflip(int i){int ai=a[i];a[i]=-ai;
  for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;C[k]+=dk;C2[k]=C[k]*C[k];}}
static void computeD(void){
  for(int i=0;i<N;i++){int ai=a[i];
    for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];D[i][k]=-2*ai*t;}}}
static void descent1(void){
  while(1){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){int ai=a[i],d=0;
      for(int k=1;k<N;k++){int t=0;if(i-k>=0)t+=a[i-k];if(i+k<N)t+=a[i+k];int dk=-2*ai*t;d+=2*C[k]*dk+dk*dk;}
      if(d<bd){bd=d;bi=i;}}
    if(bi<0)break;
    applyflip(bi);
  }
}
static void descent2(void){
  while(1){
    computeD();
    int bi=-1,bj=-1,bd=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      int k0=j-i;int e0=4*a[i]*a[j];
      int d=0;
      for(int k=1;k<N;k++){
        int dk=D[i][k]+D[j][k];
        if(k==k0)dk+=e0;
        int nc=C[k]+dk;
        d+=nc*nc-C2[k];
      }
      if(d<bd){bd=d;bi=i;bj=j;}
    }
    if(bi<0)break;
    int Ebef=energy();
    int ai=a[bi],aj=a[bj];int k0=bj-bi;int e0=4*ai*aj;
    for(int k=1;k<N;k++){int t1=0;if(bi-k>=0)t1+=a[bi-k];if(bi+k<N)t1+=a[bi+k];
      int t2=0;if(bj-k>=0)t2+=a[bj-k];if(bj+k<N)t2+=a[bj+k];
      int dk=-2*ai*t1-2*aj*t2; if(k==k0)dk+=e0;
      C[k]+=dk;C2[k]=C[k]*C[k];}
    a[bi]=-ai;a[bj]=-aj;
    if(energy()!=Ebef+bd){printf("MISMATCH\n");exit(1);}
  }
}
int main(int argc,char**argv){
  double tl=atof(argv[2]);const char*path=argv[3];
  rs=strtoull(argv[1],0,10)*6364136223846793005ULL+1442695040888963407ULL;if(!rs)rs=88172645463325252ULL;
  for(int i=0;i<10;i++)rnd();
  bestE=1<<30;double t0=clock()/CLOCKS_PER_SEC;int runs=0;long long s1=0,s2=0;
  while(1){
    if((double)clock()/CLOCKS_PER_SEC-t0>tl)break;
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    recompute();
    descent1();s1+=energy();
    descent2();descent1();descent2();descent1();
    int E=energy();s2+=E;
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));
      char b[N+2];for(int i=0;i<N;i++)b[i]=a[i]>0?'+':'-';b[N]='\n';b[N+1]=0;
      FILE*f=fopen(path,"w");if(f){fputs(b,f);fclose(f);}}
    runs++;
  }
  printf("best E=%d runs=%d avg1=%lld avg2=%lld\n",bestE,runs,runs?s1/runs:0,runs?s2/runs:0);
  return 0;
}
