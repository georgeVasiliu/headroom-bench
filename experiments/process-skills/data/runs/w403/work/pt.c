#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define R 24
static int L[N+1];
static int divs[N+1][24], ndiv[N+1];
typedef struct { int *x; int *suf; long long E; double T; } Rep;
static Rep rep[R];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static int bestx[N+1]; static long long bestE;
static void writebest(const char*fn,const int*bx){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(bx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static inline void full(Rep*r){
  int *x=r->x,*suf=r->suf; long long E=0;
  for(int d=1;d<=N;d++){int l=L[d];int t=0;int *sp=suf+d*(N+2);
    for(int m=1;m<=l;m++){t+=x[m*d];sp[m]=t;E+=(long long)t*t;}
    for(int m=l-1;m>=1;m--)sp[m]+=sp[m+1];
  }
  r->E=E;
}
static inline long long dlt(Rep*r,int i){
  long long dl=0;int xi=r->x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k],st=i/d;
    dl += -4LL*xi*(long long)r->suf[d*(N+2)+st] + 4LL*(L[d]-st+1);}
  return dl;
}
static inline void flip(Rep*r,int i,long long dl){
  int xi=r->x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k],st=i/d,l=L[d];int *sp=r->suf+d*(N+2);
    for(int t=1;t<=l;t++){ int mm = t>st?t:st; sp[t] -= 2*xi*(l-mm+1); }}
  r->x[i]=-xi; r->E+=dl;
  if(r->E<bestE){bestE=r->E;memcpy(bestx,r->x,sizeof(bestx));}
}

static Rep tmpR;
static void descend_rep(Rep*r){
  for(int pass=0;pass<300;pass++){int imp=0;
    for(int i=1;i<=N;i++){long long dl=dlt(r,i); if(dl<0){flip(r,i,dl);imp=1;}}
    if(!imp)break;}
}

int main(int argc,char**argv){
  double tb=argc>1?atof(argv[1]):30.0;
  if(argc>2)rs=strtoull(argv[2],0,10);
  double Tmax=argc>3?atof(argv[3]):400.0;
  double Tmin=argc>4?atof(argv[4]):0.15;
  if(!rs)rs=12345;
  for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  bestE=2000000000LL;
  { FILE*f=fopen("best.txt","r"); if(f){ char buf[4096]; int n=0; int c;
      while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) bestx[++n]=(c=='+')?1:-1; } }
      fclose(f); if(n==N){ Rep t2; t2.x=bestx; t2.suf=malloc((N+1)*(N+2)*sizeof(int)); t2.E=0; full(&t2); bestE=t2.E; free(t2.suf); }
      else bestE=2000000000LL; } }
  for(int r=0;r<R;r++){
    rep[r].x=malloc((N+1)*sizeof(int));
    rep[r].suf=malloc((N+1)*(N+2)*sizeof(int));
    rep[r].T=Tmin*pow(Tmax/Tmin,(double)r/(R-1));
  }
  /* init: replica 0 alternating-ish, others random */
  for(int r=0;r<R;r++){
    int *x=rep[r].x;
    for(int i=1;i<=N;i++){
      if(bestE<1000000 && r<4) x[i]=bestx[i];
      else if(r==4) x[i]=(i&1)?1:-1;
      else if(r==5) x[i]=((i%16)<8)?1:-1;
      else x[i]=(rnd64()&1)?1:-1;
    }
    full(&rep[r]);
    if(rep[r].E<bestE){bestE=rep[r].E;memcpy(bestx,x,sizeof(bestx));}
  }
  tmpR.x=malloc((N+1)*sizeof(int)); tmpR.suf=malloc((N+1)*(N+2)*sizeof(int)); tmpR.E=0; tmpR.T=0;
  fprintf(stderr,"init best %lld\n",bestE);
  clock_t t0=clock(); long long steps=0; long long swaps=0;
  long long sweep=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tb){
    sweep++;
    for(int r=0;r<R;r++){
      Rep*rp=&rep[r];
      for(int s=0;s<2000;s++){
        int i=1+(int)(rnd64()%N);
        long long dl=dlt(rp,i);
        if(dl<=0) flip(rp,i,dl);
        else { double q=-(double)dl/rp->T; if(q>-30.0 && rnd01()<exp(q)) flip(rp,i,dl); }
        steps++;
      }
    }
    /* replica exchange between adjacent */
    for(int r=0;r+1<R;r++){
      double b1=rep[r].T,b2=rep[r+1].T;
      double arg=(1.0/b1-1.0/b2)*((double)rep[r].E-(double)rep[r+1].E);
      if(arg>0 || rnd01()<exp(arg)){
        int *tx=rep[r].x; rep[r].x=rep[r+1].x; rep[r+1].x=tx;
        int *ts=rep[r].suf; rep[r].suf=rep[r+1].suf; rep[r+1].suf=ts;
        long long te=rep[r].E; rep[r].E=rep[r+1].E; rep[r+1].E=te;
        swaps++;
      }
    }
    if(sweep%50==0){
      memcpy(tmpR.x,bestx,sizeof(bestx)); full(&tmpR); descend_rep(&tmpR);
      if(tmpR.E<bestE){bestE=tmpR.E;memcpy(bestx,tmpR.x,sizeof(bestx));}
      { memcpy(tmpR.x,bestx,sizeof(bestx)); full(&tmpR);
        int k=2+(int)(rnd64()%14);
        for(int t=0;t<k;t++){int i=1+(int)(rnd64()%N);long long dl=dlt(&tmpR,i);flip(&tmpR,i,dl);}
        descend_rep(&tmpR);
        if(tmpR.E<bestE){bestE=tmpR.E;memcpy(bestx,tmpR.x,sizeof(bestx));}
      }
    }
    if(sweep%50==0){
      fprintf(stderr,"sw %lld best=%lld t=%.1f Emin=%lld\n",sweep,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC,rep[0].E);
      writebest("best.txt",bestx);
    }
  }
  writebest("best.txt",bestx);
  fprintf(stderr,"FINAL best=%lld steps=%lld swaps=%lld\n",bestE,steps,swaps);
  printf("%lld\n",bestE);
  return 0;
}
