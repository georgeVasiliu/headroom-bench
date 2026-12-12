#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NN 650
int N=NN;
int x[NN+2], L[NN+2];
int nd[NN+2], dv[NN+2][32];
int P[NN+2][NN+2];
long long T[NN+2][NN+2];
long long Cj[NN+2];
long long E;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}

void build(){
  for(int j=1;j<=N;j++){nd[j]=0;for(int d=1;d<=j;d++) if(j%d==0) dv[j][nd[j]++]=d;}
  for(int d=1;d<=N;d++) L[d]=N/d;
  for(int j=1;j<=N;j++){long long c=0;for(int t=0;t<nd[j];t++){int d=dv[j][t];c+=L[d]-j/d+1;}Cj[j]=c;}
}
void recompute(){
  E=0;
  for(int d=1;d<=N;d++){
    int t=0;
    for(int m=1;m<=L[d];m++){t+=x[d*m];P[d][m]=t;}
    long long s=0;
    for(int m=L[d];m>=1;m--){s+=P[d][m];T[d][m]=s;E+=(long long)P[d][m]*P[d][m];}
  }
}
void flip(int j){
  int dx=-2*x[j];
  for(int t=0;t<nd[j];t++){
    int d=dv[j][t],k0=j/d;
    for(int m=k0;m<=L[d];m++){
      int old=P[d][m],nw=old+dx;
      E+=(long long)nw*nw-(long long)old*old;
      P[d][m]=nw;
    }
    for(int m=1;m<k0;m++) T[d][m]+= (long long)dx*(L[d]-k0+1);
    for(int m=k0;m<=L[d];m++) T[d][m]+= (long long)dx*(L[d]-m+1);
  }
  x[j]=-x[j];
}
long long deltaJ(int j){
  long long g=0;
  for(int t=0;t<nd[j];t++){int d=dv[j][t];g+=T[d][j/d];}
  return 4*Cj[j]-4LL*x[j]*g;
}
/* steepest descent until local optimum; returns number of flips */
long long G[NN+2];
int descend(){
  int cnt=0;
  for(;;){
    for(int j=1;j<=N;j++) G[j]=0;
    for(int d=1;d<=N;d++){int Ld=L[d];for(int k=1;k<=Ld;k++) G[d*k]+=T[d][k];}
    int best=-1;long long bd=0;
    for(int j=1;j<=N;j++){
      long long dl=4*Cj[j]-4LL*x[j]*G[j];
      if(dl<bd){bd=dl;best=j;}
    }
    if(best<0) break;
    flip(best);cnt++;
  }
  return cnt;
}
void readseed(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no seed\n");exit(1);}
  int c,k=1;
  while((c=fgetc(f))!=EOF && k<=N){ if(c=='+')x[k++]=1; else if(c=='-')x[k++]=-1; }
  fclose(f);
  if(k<=N){fprintf(stderr,"short seed %d\n",k-1);exit(1);}
}
void saveseed(const char*fn,long long e){
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  build();
  const char*seedf=argc>1?argv[1]:NULL;
  const char*outf=argc>2?argv[2]:"/work/best.txt";
  double t0=argc>3?atof(argv[3]):20.0;
  double t1=argc>4?atof(argv[4]):0.6;
  long long iters=argc>5?atoll(argv[5]):20000000LL;
  int nrestart=argc>6?atoi(argv[6]):50;
  int kickk=argc>7?atoi(argv[7]):8;
  if(seedf){readseed(seedf);} else {for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;}
  recompute();
  descend();
  long long bestE=E; saveseed(outf,E);
  printf("start descend -> %lld\n",E); fflush(stdout);
  long long per=iters/nrestart; if(per<1000)per=1000;
  for(int r=0;r<nrestart;r++){
    /* kick */
    if(r>0){ for(int t=0;t<kickk;t++) flip(1+(int)(rnd()%N)); }
    recompute();
    long long locbest=E;
    for(long long it=0;it<per;it++){
      double frac=(double)it/per;
      double Tc=t0*pow(t1/t0,frac);
      int j=1+(int)(rnd()%N);
      long long dl=deltaJ(j);
      if(dl<=0 || rnd01()<exp(-(double)dl/Tc)) flip(j);
    }
    descend();
    if(E<locbest) locbest=E;
    if(E<bestE){bestE=E;saveseed(outf,E);printf("r%d new best %lld\n",r,bestE);fflush(stdout);}
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
