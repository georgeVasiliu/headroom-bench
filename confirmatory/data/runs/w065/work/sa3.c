#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
#define MAXELEM 5000
#define MAXDIV 32
static int v2t[N+2];
static int x[N+2], Ld[N+2], off[N+2], A[MAXELEM], divs[N+2][MAXDIV], ndiv[N+2];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]; }
  for(int j=1;j<=N;j++){int c=0,m=j; while(m%2==0){m/=2;c++;} v2t[j]=c;}
  for(int d=1;d<=N;d++) ndiv[d]=0;
  for(int d=1;d<=N;d++) for(int j=d;j<=N;j+=d) divs[j][ndiv[j]++]=d;
  if(tot>MAXELEM){fprintf(stderr,"ovf\n");exit(1);}
}
static long long fullEnergy(const int*xx){
  long long e=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; e+=(long long)t*t; } }
  return e;
}
static void rebuild(void){
  E=0;
  for(int d=1;d<=N;d++){ int t=0, base=off[d];
    for(int m=1;m<=Ld[d];m++){ t+=x[m*d]; A[base+m-1]=t; E+=(long long)t*t; } }
}
static inline long long deltaE(int j){
  int delta=-2*x[j]; long long dE=0;
  for(int t=0;t<ndiv[j];t++){
    int d=divs[j][t]; int k=j/d; int base=off[d]+k-1; int L=Ld[d]; int len=L-k+1;
    int s=0; for(int m=base;m<off[d]+L;m++) s+=A[m];
    dE += 2LL*delta*s + 4LL*len;
  }
  return dE;
}
static inline void applyFlip(int j){
  int delta=-2*x[j]; x[j]=-x[j];
  for(int t=0;t<ndiv[j];t++){
    int d=divs[j][t]; int k=j/d; int base=off[d]+k-1; int end=off[d]+Ld[d];
    for(int m=base;m<end;m++) A[m]+=delta;
  }
}
static int bestx[N+2]; static long long bestE;
static void descent(void){
  int improved=1, rounds=0;
  while(improved && rounds<100000){ improved=0; rounds++;
    for(int j=1;j<=N;j++){ long long d=deltaE(j); if(d<0){ applyFlip(j); E+=d; improved=1; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));} } }
  }
}
static void pairdescent(int maxpass){
  for(int pass=0;pass<maxpass;pass++){
    int imp=0;
    for(int a=1;a<=N;a++){
      long long da=deltaE(a); applyFlip(a); E+=da;
      int bb=-1; long long bd=0;
      for(int b=1;b<=N;b++){ if(b==a) continue; long long db=deltaE(b); if(db<bd){bd=db;bb=b;} }
      if(bb>=0 && da+bd<0){ applyFlip(bb); E+=bd; imp=1; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));} }
      else { applyFlip(a); E-=da; }
    }
    if(!imp) break;
  }
}
static void savebest(void){
  FILE*f=fopen("/work/best_c.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  setup();
  long long seed = argc>1?atoll(argv[1]):1;
  int cycles = argc>2?atoi(argv[2]):5;
  long long steps = argc>3?atoll(argv[3]):10000000;
  double T0 = argc>4?atof(argv[4]):-1;
  double T1 = argc>5?atof(argv[5]):0.6;
  int initmode = argc>6?atoi(argv[6]):0;
  double tscale = argc>7?atof(argv[7]):0.3;
  int lev = argc>8?atoi(argv[8]):-1;
  rs = (unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=12345;
  if(initmode==0){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  else { FILE*f=fopen("/work/init.txt","r"); if(!f){fprintf(stderr,"no init\n");return 1;}
    int n=0,c; while((c=fgetc(f))!=EOF){ if(c=='+'){x[++n]=1;} else if(c=='-'){x[++n]=-1;} }
    fclose(f); if(n!=N){fprintf(stderr,"bad len %d\n",n);return 1;} }
  rebuild();
  bestE=E; memcpy(bestx,x,sizeof(x));
  double sumabs=0;
  for(int i=0;i<3000;i++){ int j; do{ j=1+rnd()%N; }while(lev>=0&&v2t[j]!=lev); long long d=deltaE(j); sumabs += d<0?-d:d; }
  double avgabs=sumabs/3000.0;
  if(T0<=0) T0 = avgabs*tscale;
  for(int cy=0;cy<cycles;cy++){
    /* start cycle from best */
    memcpy(x,bestx,sizeof(x)); rebuild();
    double t0 = T0 * pow(0.8,(double)cy);   /* cool down over cycles */
    double lnT = log(T1/t0);
    for(long long s=0;s<steps;s++){
      double T = t0*exp(lnT*((double)s/steps));
      int j; do { j = 1+(int)(rnd()%(unsigned)N); } while(lev>=0 && v2t[j]!=lev);
      long long d = deltaE(j);
      if(d<=0 || rnd01() < exp(-(double)d/T)){ applyFlip(j); E+=d;
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
      }
    }
    descent();
    if(cy<3) pairdescent(3);
    descent();
    fprintf(stderr,"cycle %d E=%lld best=%lld\n",cy,E,bestE);
  }
  savebest();
  long long fe=fullEnergy(bestx);
  printf("seed %lld best %lld full %lld %s\n",seed,bestE,fe,fe==bestE?"OK":"MISMATCH");
  return 0;
}
