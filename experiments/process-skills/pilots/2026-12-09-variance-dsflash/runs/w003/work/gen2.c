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
static double exptab[8192];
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
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:5;
  const char*seedf=argc>3?argv[3]:"bestmult.txt";
  for(int i=0;i<8192;i++) exptab[i]=exp(-(double)i/8192.0*40.0);
  for(int d=1;d<=N;d++){M[d]=N/d;ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  off[0]=0;for(int d=1;d<=N;d++)off[d]=off[d-1]+M[d-1]+1;
  Q=malloc(sizeof(int)*(off[N]+M[N]+2));
  FILE*fi=fopen(seedf,"r");
  int cnt=0;
  if(fi){int c; while((c=fgetc(fi))!=EOF && cnt<N){ if(c=='+'){x[++cnt]=1;} else if(c=='-'){x[++cnt]=-1;} } fclose(fi);}
  while(cnt<N){x[++cnt]=(rnd()&1)?1:-1;}
  rebuild();
  long long bestE=Ecur; int *bestx=malloc(sizeof(int)*(N+1)); memcpy(bestx,x,sizeof(int)*(N+1));
  fprintf(stderr,"start E=%lld\n",Ecur);
  clock_t t0=clock();
  double T0=4.0,T1=0.15;
  long long it=0;
  int L=300000;
  int noimp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tl) break;
    double frac=(double)(it%L)/L;
    double T=T0*pow(T1/T0,frac);
    int j=1+rndi(N);
    long long dE=flip(j);
    if(dE>0){
      double u=(double)(rnd()>>11)/9007199254740992.0;
      double z=(double)dE/T*8192.0/40.0; int zi=(int)z;
      if(zi>=8191 || u>=exptab[zi]) flip(j);
    }
    it++;
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(N+1));noimp=0;
      FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
      fprintf(stderr,"best %lld it %lld t %.1f\n",bestE,it,(double)(clock()-t0)/CLOCKS_PER_SEC);
    } else noimp++;
    if((it%L)==0){
      // reset to best
      memcpy(x,bestx,sizeof(int)*(N+1)); rebuild();
      if(noimp>L*4){ // random restart
        for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
        rebuild(); noimp=0;
      }
    }
  }
  printf("BEST %lld iters %lld rate %.0f/s\n",bestE,it,(double)it/((double)(clock()-t0)/CLOCKS_PER_SEC));
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
