#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define MAXELEM 5000
#define MAXDIV 32
static int x[N+2], Ld[N+2], off[N+2], A[MAXELEM], divs[N+2][MAXDIV], ndiv[N+2];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]; }
  for(int d=1;d<=N;d++) ndiv[d]=0;
  for(int d=1;d<=N;d++) for(int j=d;j<=N;j+=d) divs[j][ndiv[j]++]=d;
  if(tot>MAXELEM){fprintf(stderr,"ovf\n");exit(1);}
}
static long long fullEnergy(const int*xx){ long long e=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; e+=(long long)t*t; } } return e; }
static void rebuild(void){ E=0;
  for(int d=1;d<=N;d++){ int t=0, base=off[d];
    for(int m=1;m<=Ld[d];m++){ t+=x[m*d]; A[base+m-1]=t; E+=(long long)t*t; } } }
static inline long long deltaE(int j){
  int delta=-2*x[j]; long long dE=0;
  for(int t=0;t<ndiv[j];t++){
    int d=divs[j][t]; int k=j/d; int base=off[d]+k-1; int L=Ld[d]; int len=L-k+1;
    int s=0; for(int m=base;m<off[d]+L;m++) s+=A[m];
    dE += 2LL*delta*s + 4LL*len;
  } return dE;
}
static inline void applyFlip(int j){
  int delta=-2*x[j]; x[j]=-x[j];
  for(int t=0;t<ndiv[j];t++){
    int d=divs[j][t]; int k=j/d; int base=off[d]+k-1; int end=off[d]+Ld[d];
    for(int m=base;m<end;m++) A[m]+=delta;
  }
}
static int bestx[N+2]; static long long bestE;
static void savebest(void){ FILE*f=fopen("/work/best_c.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int perm[N+2];
static void shuffleperm(void){ for(int i=1;i<=N;i++) perm[i]=i;
  for(int i=N;i>1;i--){ int k=1+(int)(rnd()%(unsigned)i); int t=perm[i];perm[i]=perm[k];perm[k]=t; } }
static void descent(void){
  for(int sw=0;sw<60;sw++){ int imp=0;
    for(int k=1;k<=N;k++){ int j=perm[k]; long long d=deltaE(j); if(d<0){ applyFlip(j); E+=d; imp=1; } }
    if(!imp) break; }
}
static void pairdescent(int maxpass){
  for(int pass=0;pass<maxpass;pass++){ int imp=0;
    for(int a=1;a<=N;a++){
      long long da=deltaE(a); applyFlip(a); E+=da;
      int bb=-1; long long bd=0;
      for(int b=1;b<=N;b++){ if(b==a) continue; long long db=deltaE(b); if(db<bd){bd=db;bb=b;} }
      if(bb>=0 && da+bd<0){ applyFlip(bb); E+=bd; imp=1; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();} }
      else { applyFlip(a); E-=da; }
    }
    if(!imp) break; }
}
int main(int argc,char**argv){
  setup();
  long long seed=argc>1?atoll(argv[1]):1;
  long long iters=argc>2?atoll(argv[2]):1000000;
  int initmode=argc>3?atoi(argv[3]):1;
  rs=(unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=12345;
  if(initmode==0){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  else { FILE*f=fopen("/work/init.txt","r"); if(!f){fprintf(stderr,"no init\n");return 1;}
    int n=0,c; while((c=fgetc(f))!=EOF){ if(c=='+'){x[++n]=1;} else if(c=='-'){x[++n]=-1;} }
    fclose(f); if(n!=N){fprintf(stderr,"bad len %d\n",n);return 1;} }
  rebuild(); bestE=E; memcpy(bestx,x,sizeof(x));
  shuffleperm(); descent(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
  pairdescent(4); descent(); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
  fprintf(stderr,"start E=%lld\n",bestE);
  int fail=0;
  for(long long it=0; it<iters; it++){
    int p = 2 + (int)(rnd()%8) + (fail/300);
    if(p>120) p=120;
    for(int t=0;t<p;t++){ int j=1+(int)(rnd()%(unsigned)N); applyFlip(j); E+=deltaE(j); }
    /* note: deltaE after flip returns negative of change; recompute properly */
    rebuild();
    shuffleperm(); descent();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); fail=0;
      if((it&1023)==0) fprintf(stderr,"it=%lld best=%lld\n",it,bestE);
    } else {
      fail++;
      if(E>bestE){ memcpy(x,bestx,sizeof(x)); rebuild(); }
    }
    if((it%500)==499){ memcpy(x,bestx,sizeof(x)); rebuild(); pairdescent(1); descent();
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();} }
  }
  long long fe=fullEnergy(bestx);
  printf("seed %lld best %lld full %lld %s\n",seed,bestE,fe,fe==bestE?"OK":"MISMATCH");
  return 0;
}
