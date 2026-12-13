#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N][N], Ac[N][N], Adiag[N];
static int xi[N], g[N], bestx[N], cur[N], d1[N];
static long long bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (xr()>>11)*0x1.0p-53;}
static long long Ecur(){long long e=0;for(int i=0;i<N;i++)e+=(long long)xi[i]*g[i];return e;}
static void setx(int *src){memcpy(xi,src,N*sizeof(int));for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s+=A[i][j]*xi[j];g[i]=s;}}
static inline void flip1(int p){int xp=xi[p];xi[p]=-xp;int*c=Ac[p];int t=-2*xp;for(int i=0;i<N;i++)g[i]+=t*c[i];}
static void writefile(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void consider(long long e){if(e<bestE){bestE=e;memcpy(bestx,xi,N*sizeof(int));writefile("best3.txt");fprintf(stderr,"best %lld\n",e);}}
static void descent(){
  for(;;){
    for(int p=0;p<N;p++)d1[p]=-4*xi[p]*g[p]+Adiag[p];
    int bp=-1;long long bd=0;
    for(int p=0;p<N;p++)if(d1[p]<bd){bd=d1[p];bp=p;}
    if(bp>=0){flip1(bp);continue;}
    long long bd2=0;int bp2=-1,bq2=-1;
    for(int p=0;p<N;p++){int *Ap=A[p];int xp=xi[p];
      for(int q=p+1;q<N;q++){long long d=(long long)d1[p]+d1[q]+8LL*Ap[q]*xp*xi[q];
        if(d<bd2){bd2=d;bp2=p;bq2=q;}}}
    if(bp2<0)break;
    flip1(bp2);flip1(bq2);
  }
}
static int threeflip(){ // one best 3-flip improving move, if any
  for(int p=0;p<N;p++)d1[p]=-4*xi[p]*g[p]+Adiag[p];
  long long bd=0;int a=-1,b=-1,c=-1;
  for(int p=0;p<N;p++){int*Ap=A[p];int xp=xi[p];
    for(int q=p+1;q<N;q++){long long d2=(long long)d1[p]+d1[q]+8LL*Ap[q]*xp*xi[q];
      int *Aq=A[q];int xq=xi[q];
      for(int r=q+1;r<N;r++){long long d=d2+d1[r]+8LL*Ap[r]*xp*xi[r]+8LL*Aq[r]*xq*xi[r];
        if(d<bd){bd=d;a=p;b=q;c=r;}}}}
  if(a<0)return 0;
  flip1(a);flip1(b);flip1(c);return 1;
}
int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):30.0;
  rs^=argc>2?(unsigned long long)atoll(argv[2])*2654435761ULL:999ULL;
  for(int d=1;d<=N;d++){int nd=N/d;for(int k=1;k<=nd;k++)for(int l=k;l<=nd;l++){
      int w=nd-l+1;A[k*d-1][l*d-1]+=w;if(k!=l)A[l*d-1][k*d-1]+=w;}}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)Ac[j][i]=A[i][j];
  for(int p=0;p<N;p++)Adiag[p]=4*A[p][p];
  char init[256]="best2.txt";
  if(argc>3)strncpy(init,argv[3],200);
  FILE*f=fopen(init,"r");int c,i=0;while((c=fgetc(f))!=EOF&&i<N){if(c=='+')cur[i++]=1;else if(c=='-')cur[i++]=-1;}fclose(f);
  setx(cur);descent();bestE=Ecur();memcpy(bestx,xi,N*sizeof(int));writefile("best3.txt");
  fprintf(stderr,"start %lld\n",bestE);
  clock_t t0=clock();int rounds=0;long long curE=bestE;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<budget){
    rounds++;
    double u=urand();
    if(u<0.10){for(int p=0;p<N;p++)cur[p]=urand()<0.5?1:-1;}
    else{memcpy(cur,bestx,N*sizeof(int));int k;
      if(u<0.55)k=2+(int)(urand()*8);else if(u<0.9)k=8+(int)(urand()*12);else k=15+(int)(urand()*25);
      for(int t=0;t<k;t++){int p=(int)(urand()*N);cur[p]=-cur[p];}}
    setx(cur);descent();
    long long e=Ecur();
    consider(e);
    // Metropolis at local-optimum level
    if(e<=curE||urand()<exp(-(double)(e-curE)/25.0)){curE=e;memcpy(bestx,xi,N*sizeof(int));
      if(e>bestE){} }
    else {memcpy(cur,bestx,N*sizeof(int));}
    if(rounds%400==0)fprintf(stderr,"r%d best %lld\n",rounds,bestE);
  }
  // final deep: 3-flip improvements then descent
  memcpy(xi,bestx,N*sizeof(int));setx(xi);descent();
  for(int t=0;t<40;t++){if(!threeflip())break;descent();consider(Ecur());}
  fprintf(stderr,"FINAL %lld rounds %d\n",bestE,rounds);
  return 0;
}
