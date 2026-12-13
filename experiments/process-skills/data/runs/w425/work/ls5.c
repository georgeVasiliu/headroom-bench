#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1], bx[N+1];
static int cj[N+1];
static long long T[N+1], dj[N+1];
static int divs[N+1][32], ndiv[N+1];
static int gtab[N+1][N+1];
static int mtab[N+1][N+1];
static long long E, bestE;
static const char*OUTF="best.txt";
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static void build(){
  for(int j=1;j<=N;j++){
    cj[j]=0;ndiv[j]=0;
    for(int d=1;d<=j;d++) if(j%d==0){divs[j][ndiv[j]++]=d; cj[j]+=N/d-j/d+1;}
  }
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int a=i,b=j;while(b){int t=a%b;a=b;b=t;}gtab[i][j]=a;}
  for(int g=1;g<=N;g++)for(int M=g;M<=N;M++){int s=0;for(int d=1;d<=g;d++)if(g%d==0)s+=N/d-M/d+1;mtab[g][M]=s;}
}
/* recompute T and dj from scratch: T[j]=sum over pairs containing j of S(d,m) */
static void initT(){
  for(int j=0;j<=N;j++)T[j]=0;
  for(int d=1;d<=N;d++){
    int L=N/d,t=0;
    for(int m=1;m<=L;m++){ t+=x[m*d];
      for(int k=m;k>=1;k--){ /* pair (d,m) contains d,2d,...,md */ }
    }
  }
  /* simpler: T[j] = sum_{d|j} U(d,j/d), U(d,k)=sum_{m>=k} S(d,m) */
  for(int d=1;d<=N;d++){
    int L=N/d; static long long U[700];
    int t=0; long long suf=0; static int Sv[700];
    for(int m=1;m<=L;m++){t+=x[m*d];Sv[m]=t;}
    suf=0; for(int m=L;m>=1;m--){suf+=Sv[m];U[m]=suf;}
    for(int k=1;k<=L;k++) T[k*d]+=U[k];
  }
  for(int j=1;j<=N;j++) dj[j]=4LL*cj[j]-4LL*x[j]*T[j];
  E=0;
  for(int d=1;d<=N;d++){int L=N/d,t=0;for(int m=1;m<=L;m++){t+=x[m*d];E+=(long long)t*t;}}
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void flipj(int j){
  int o=x[j];
  E+=dj[j];
  x[j]=-o;
  int s2=-2*o;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int L=N/d; int lo=j/d;
    /* for k<=lo: delta = s2*(L-lo+1); for k>lo: s2*(L-k+1) */
    int base=s2*(L-lo+1);
    int k;
    for(k=1;k<=lo;k++){ T[k*d]+=base; dj[k*d]=4LL*cj[k*d]-4LL*x[k*d]*T[k*d]; }
    int v=base;
    for(k=lo+1;k<=L;k++){ v-=s2; T[k*d]+=v; dj[k*d]=4LL*cj[k*d]-4LL*x[k*d]*T[k*d]; }
  }
}
static void recomputeTfull(){ /* validation */
  initT();
}
static void descend(){ int f=1; while(f){f=0; for(int j=1;j<=N;j++){ if(dj[j]<0){flipj(j);f=1;} } } }
static int twoflip(){
  long long bd=0;int bj=0,bk=0;
  for(int j=1;j<=N;j++)for(int k=j+1;k<=N;k++){
    long long d=dj[j]+dj[k]+8LL*x[j]*x[k]*mtab[gtab[j][k]][k];
    if(d<bd){bd=d;bj=j;bk=k;}
  }
  if(bd<0){flipj(bj);flipj(bk);return 1;}
  return 0;
}
static void polish(){ descend(); while(twoflip()); }
int main(int argc,char**argv){
  build();
  const char*initf=argc>1?argv[1]:"";
  if(strlen(initf)>0){
    FILE*f=fopen(initf,"r");int i=1;int ch;
    while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){x[i++]=1;} else if(ch=='-'){x[i++]=-1;} }
    fclose(f);
  } else { for(int i=1;i<=N;i++)x[i]=(rndi(2)?1:-1); }
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  for(int i=0;i<200;i++) rnd();
  int steps = argc>3?atoi(argv[3]):2000000;
  int tenureBase = argc>4?atoi(argv[4]):8;
  int tenureRand = argc>5?atoi(argv[5]):12;
  initT();
  long long E0=E;
  /* validate */
  { long long tmp=E; int j=rndi(N)+1; long long d0=dj[j]; flipj(j); long long E1=E; recomputeTfull(); if(E!=E1){printf("MISMATCH %lld %lld\n",E,E1);} 
    /* also check dj consistency */
    long long dsave[N+1]; memcpy(dsave,dj,sizeof(dj)); recomputeTfull(); for(int q=1;q<=N;q++) if(dsave[q]!=dj[q]){printf("DJ MISMATCH %d\n",q);break;}
    E=E1; }
  polish();
  bestE=E; memcpy(bx,x,sizeof(x)); save(OUTF);
  fprintf(stderr,"init %lld\n",bestE);
  int tabu[N+1]; for(int i=0;i<=N;i++)tabu[i]=0;
  int lastimp=0;
  int acclim = argc>6?atoi(argv[6]):300000;
  int polimp = argc>7?atoi(argv[7]):0;
  if(argc>8) OUTF=argv[8];
  for(int it=1;it<=steps;it++){
    long long bd=1LL<<60;int bj=0;
    for(int j=1;j<=N;j++){
      if(tabu[j]>it && !(E+dj[j]<bestE)) continue;
      if(dj[j]<bd){bd=dj[j];bj=j;}
    }
    if(bj==0){ for(int j=1;j<=N;j++) if(dj[j]<bd){bd=dj[j];bj=j;} }
    flipj(bj);
    tabu[bj]=it+tenureBase+rndi(tenureRand);
    if(E<bestE){
      bestE=E; memcpy(bx,x,sizeof(bx)); lastimp=it; save(OUTF);
      fprintf(stderr,"it %d best %lld\n",it,bestE);
      if(polimp){ long long e0=E; polish(); if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save(OUTF);} }
    }
    if(it-lastimp>acclim){
      memcpy(x,bx,sizeof(x)); initT();
      int k=3+rndi(12);
      for(int t=0;t<k;t++) flipj(rndi(N)+1);
      polish();
      lastimp=it;
      if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save(OUTF);fprintf(stderr,"r %d best %lld\n",it,bestE);}
      for(int i=0;i<=N;i++)tabu[i]=0;
    }
  }
  memcpy(x,bx,sizeof(x)); initT(); polish();
  if(E<bestE){bestE=E;save(OUTF);}
  printf("%lld\n",bestE);
  return 0;
}
