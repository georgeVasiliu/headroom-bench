#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], M[N+1], off[N+1], *Q;
static int divs[N+1][32], ndiv[N+1];
static long long Ecur;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static void rebuild(){
  for(int d=1;d<=N;d++){int *q=Q+off[d];int t=0;
    for(int m=1;m<=M[d];m++){t+=x[m*d];q[m]=t;}
    long long acc=0;for(int m=1;m<=M[d];m++){acc+=q[m];q[m]=(int)acc;}}
  Ecur=0;
  for(int d=1;d<=N;d++){int *q=Q+off[d];
    for(int m=1;m<=M[d];m++){long long P=q[m]-(m>1?q[m-1]:0);Ecur+=P*P;}}
}
static inline long long flip(int j){
  int delta=-2*x[j];long long dE=0;int *dv=divs[j];int nd=ndiv[j];
  for(int i=0;i<nd;i++){int d=dv[i];int k=j/d;int *q=Q+off[d];int Md=M[d];
    long long T=(long long)q[Md]-(k>1?(long long)q[k-1]:0);
    dE+=2LL*delta*T+4LL*(Md-k+1);
    for(int m=k;m<=Md;m++)q[m]+=(int)(delta*(m-k+1));}
  x[j]=-x[j];Ecur+=dE;return dE;
}
static int g[N+1];
static void calcg(){
  for(int j=1;j<=N;j++)g[j]=0;
  for(int d=1;d<=N;d++){int Md=M[d];int *q=Q+off[d];int QT=q[Md];
    for(int i=1;i<=Md;i++){int j=i*d;int T=QT-(i>1?q[i-1]:0);
      g[j]+=-4*x[j]*T+4*(Md-i+1);}}
}
static int sideon, maxside, bestonly;
static long long descend(){
  long long steps=0; int siderun=0;
  while(1){
    calcg(); int bj=0,bg=0;
    for(int j=1;j<=N;j++)if(g[j]<bg){bg=g[j];bj=j;}
    if(bj){flip(bj);steps++;siderun=0;continue;}
    if(!sideon)break;
    int cnt=0;for(int j=1;j<=N;j++)if(g[j]==0)cnt++;
    if(cnt==0||siderun>=maxside)break;
    int pick=rndi(cnt),c2=0,ch=0;
    for(int j=1;j<=N;j++)if(g[j]==0){if(c2==pick){ch=j;break;}c2++;}
    flip(ch);steps++;siderun++;
  }
  return steps;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:5;
  const char*seedf=argc>3?argv[3]:"best.txt";
  double accp=argc>4?atof(argv[4]):0.02;
  sideon=argc>5?atoi(argv[5]):0;
  maxside=argc>6?atoi(argv[6]):60;
  int kmax=argc>7?atoi(argv[7]):4;
  for(int d=1;d<=N;d++){M[d]=N/d;ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  off[0]=0;for(int d=1;d<=N;d++)off[d]=off[d-1]+M[d-1]+1;
  Q=malloc(sizeof(int)*(off[N]+M[N]+2));
  FILE*fi=fopen(seedf,"r");int cnt=0;
  if(fi){int c;while((c=fgetc(fi))!=EOF&&cnt<N){if(c=='+')x[++cnt]=1;else if(c=='-')x[++cnt]=-1;}fclose(fi);}
  while(cnt<N)x[++cnt]=(rnd()&1)?1:-1;
  rebuild();
  int *bestx=malloc(sizeof(int)*(N+1));
  descend(); long long bestE=Ecur; memcpy(bestx,x,sizeof(int)*(N+1));
  fprintf(stderr,"start %lld\n",Ecur);
  int *curx=malloc(sizeof(int)*(N+1)); memcpy(curx,bestx,sizeof(int)*(N+1)); long long curE=bestE;
  double T0=argc>8?atof(argv[8]):60.0, T1=argc>9?atof(argv[9]):4.0;
  clock_t t0=clock();long long nloc=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;if(el>tl)break;
    long long prevE=Ecur;
    int mode=rndi(3);
    if(mode==0){ int d=2+rndi(30); for(int i=d;i<=N;i+=d) flip(i); }
    else { int k=1+rndi(kmax); if((rnd()&7)==0) k=1+rndi(kmax*4);
      for(int c=0;c<k;c++){int j=1+rndi(N);flip(j);} }
    descend(); nloc++;
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(N+1));
      FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
      fprintf(stderr,"best %lld loc %lld t %.1f\n",bestE,nloc,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    double u=(double)(rnd()>>11)/9007199254740992.0;
    double T=T0*pow(T1/T0,(double)(nloc%50000)/50000.0);
    int acc = (Ecur<=prevE) || (u < exp(-(double)(Ecur-prevE)/T));
    if(!acc){memcpy(x,curx,sizeof(int)*(N+1));rebuild();}
    else {memcpy(curx,x,sizeof(int)*(N+1));curE=Ecur;}
  }
  printf("BEST %lld locs %lld\n",bestE,nloc);
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
