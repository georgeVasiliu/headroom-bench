#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1],L[N+1],off[N+1],*T;
static long long E;
static int ndiv[N+1],*divs[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void setup(){int tot=0;for(int d=1;d<=N;d++){L[d]=N/d;off[d]=tot;tot+=L[d];}T=malloc(sizeof(int)*tot);
 for(int j=1;j<=N;j++){int c=0;for(int d=1;d<=j;d++)if(j%d==0)c++;ndiv[j]=c;divs[j]=malloc(sizeof(int)*c);c=0;for(int d=1;d<=j;d++)if(j%d==0)divs[j][c++]=d;}}
static void buildT(){for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=L[d];m++){t+=x[m*d];T[off[d]+m-1]=t;}}
 E=0;for(int d=1;d<=N;d++)for(int m=0;m<L[d];m++)E+=(long long)T[off[d]+m]*T[off[d]+m];}
static inline long long delta(int j){int dT=-2*x[j];long long s=0,cnt=0;
 for(int q=0;q<ndiv[j];q++){int d=divs[j][q],k=j/d;int*t=T+off[d];for(int m=k;m<=L[d];m++)s+=t[m-1];cnt+=L[d]-k+1;}
 return 2LL*dT*s+4*cnt;}
static inline void apply(int j){int dT=-2*x[j];
 for(int q=0;q<ndiv[j];q++){int d=divs[j][q],k=j/d;int*t=T+off[d];for(int m=k;m<=L[d];m++)t[m-1]+=dT;}x[j]=-x[j];}
static char bestx[N+2]; static long long bestE;
static void savec(){FILE*f=fopen("/work/best.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void checkbest(){if(E<bestE){bestE=E;savec();}}
static void descent(){ /* steepest descent */
  while(1){ long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long d=delta(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0)break; apply(bj); E+=bd; checkbest(); }
}
static void sa(long long iters,double T0,double T1){
  for(long long it=0;it<iters;it++){
    double temp=T0*pow(T1/T0,(double)it/(double)iters);
    int j=1+(int)(rnd()%N); long long d=delta(j);
    if(d<=0||urand()<exp(-(double)d/temp)){apply(j);E+=d;checkbest();}
  }
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+999; if(!rs)rs=88172645463325252ULL;
  int initmode=atoi(argv[3]);
  setup();
  if(initmode==0){for(int i=1;i<=N;i++){int s=0,t=i;while(t){s^=t&1;t>>=1;}x[i]=s?-1:1;}}
  else if(initmode==1){for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;}
  else { FILE*f=fopen(argv[4],"r"); int c,k=1; while((c=fgetc(f))!=EOF&&k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} } fclose(f); }
  buildT(); bestE=E; savec();
  clock_t t0=clock(); double elapsed=0; int cyc=0;
  while(elapsed<secs){
    double tstart = (cyc%4==0)? 8.0 : 2.0; cyc++;
    sa(4000000, tstart, 0.05);
    descent();
    elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
  }
  fprintf(stderr,"best=%lld\n",bestE); return 0;
}
