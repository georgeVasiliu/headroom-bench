#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], M[N+1], off[N+1];
static int *Q;
static int divs[N+1][32], ndiv[N+1];
static long long Ecur;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static void rebuild(){
  for(int d=1;d<=N;d++){
    int *q=Q+off[d]; int t=0;
    for(int m=1;m<=M[d];m++){t+=x[m*d];q[m]=t;}
    long long acc=0; for(int m=1;m<=M[d];m++){acc+=q[m];q[m]=(int)acc;}
  }
  Ecur=0;
  for(int d=1;d<=N;d++){int *q=Q+off[d];
    for(int m=1;m<=M[d];m++){long long P=q[m]-(m>1?q[m-1]:0); Ecur+=P*P;}}
}
static inline long long flip(int j){
  int delta=-2*x[j]; long long dE=0;
  int *dv=divs[j]; int nd=ndiv[j];
  for(int i=0;i<nd;i++){
    int d=dv[i]; int k=j/d; int *q=Q+off[d]; int Md=M[d];
    long long T=(long long)q[Md]-(k>1?(long long)q[k-1]:0);
    dE += 2LL*delta*T + 4LL*(Md-k+1);
    for(int m=k;m<=Md;m++) q[m]+=(int)(delta*(m-k+1));
  }
  x[j]=-x[j]; Ecur+=dE; return dE;
}
static int g[N+1];
static void calcg(){
  for(int j=1;j<=N;j++) g[j]=0;
  for(int d=1;d<=N;d++){
    int Md=M[d]; int *q=Q+off[d]; int QT=q[Md];
    for(int i=1;i<=Md;i++){
      int j=i*d;
      int T=QT-(i>1?q[i-1]:0);
      g[j] += -4*x[j]*T + 4*(Md-i+1);
    }
  }
}
static int sideways=1; static int maxside=60;
static int desc_core(){
  int steps=0;
  while(1){
    calcg();
    int bj=0; int bg=0;
    for(int j=1;j<=N;j++) if(g[j]<bg){bg=g[j];bj=j;}
    if(!bj){ if(!sideways) break; int cnt=0; for(int j=1;j<=N;j++) if(g[j]==0) cnt++; if(cnt==0) break; int pick=1+rndi(cnt); int c2=0,ch=0; for(int j=1;j<=N;j++){ if(g[j]==0){ if(c2==pick-1){ch=j;break;} c2++; } } flip(ch); steps++; if(steps>maxside) break; continue; }
    flip(bj); steps++;
  }
  return steps;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:5;
  const char*seedf=argc>3?argv[3]:"best.txt";
  double accp=argc>4?atof(argv[4]):0.02;
  for(int d=1;d<=N;d++){M[d]=N/d;ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  off[0]=0;for(int d=1;d<=N;d++)off[d]=off[d-1]+M[d-1]+1;
  Q=malloc(sizeof(int)*(off[N]+M[N]+2));
  FILE*fi=fopen(seedf,"r"); int cnt=0;
  if(fi){int c; while((c=fgetc(fi))!=EOF && cnt<N){ if(c=='+')x[++cnt]=1; else if(c=='-')x[++cnt]=-1;} fclose(fi);}
  while(cnt<N)x[++cnt]=(rnd()&1)?1:-1;
  rebuild();
  int *bestx=malloc(sizeof(int)*(N+1)); memcpy(bestx,x,sizeof(int)*(N+1));
  descend();
  long long bestE=Ecur; memcpy(bestx,x,sizeof(int)*(N+1));
  fprintf(stderr,"initial local opt %lld\n",Ecur);
  clock_t t0=clock(); long long nloc=0,nstep=0;
  int curE_ok=1;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tl) break;
    long long prevE=Ecur;
    int k=1+rndi(5);
    for(int c=0;c<k;c++){int j=1+rndi(N); if(x[j]) flip(j);}
    nstep+=descend(); nloc++;
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(N+1));
      FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
      fprintf(stderr,"best %lld loc %lld t %.1f\n",bestE,nloc,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
    double u=(double)(rnd()>>11)/9007199254740992.0;
    if(Ecur>prevE && u>accp){ memcpy(x,bestx,sizeof(int)*(N+1)); rebuild(); }
  }
  printf("BEST %lld locs %lld steps %lld\n",bestE,nloc,nstep);
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
