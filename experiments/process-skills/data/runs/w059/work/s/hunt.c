#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
#define PN (3*N+8)
static int aa[PN];
static int C[N];
static int D[N];
static long long E;
static int best_a[N];
static long long bestE;
static const char *BESTPATH="/work/best.txt";

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void computeE(void){
  E=0; const int*a1=aa+N;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;}
}
static inline void all_deltas(int *d){
  const int *p=aa+N;
  for(int j=0;j<N;j++) d[j]=0;
  for(int k=1;k<N;k++){
    const int ck=C[k]; const int *pp=p+k, *pm=p-k;
    for(int j=0;j<N;j++){
      int dk=-2*p[j]*(pp[j]+pm[j]);
      d[j]+=2*ck*dk+dk*dk;
    }
  }
}
static inline void doflip(int j){
  int *p=aa+N+j; int aj=p[0]; long long d=0;
  for(int k=1;k<N;k++){
    int dk=-2*aj*(p[k]+p[-k]);
    d+=2LL*C[k]*dk+(long long)dk*dk; C[k]+=dk;
  }
  p[0]=-p[0]; E+=d;
}
static void savebest(void){
  FILE*f=fopen(BESTPATH,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void record(void){ if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();} }
static void loadbest(void){ memcpy(aa+N,best_a,N*sizeof(int)); computeE(); }
static int loadstr(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int n=0,ch;
  while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+') aa[N+n++]=1; else if(ch=='-') aa[N+n++]=-1; }
  fclose(f); if(n!=N) return 0;
  computeE(); return 1;
}
static void descend(void){
  for(;;){
    all_deltas(D);
    int bj=-1,bd=0;
    for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return;
    doflip(bj); record();
  }
}
static int legsym(int i,int p){
  if(i==0) return 1;
  long long b=i%p,e=(p-1)/2,res=1;
  while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1; }
  return (res==1)?1:-1;
}
/* SA restricted to positions [lo,N) */
static void sa_range(int lo,double T0,double T1,long long steps,double deadline){
  double lt0=log(T0), lt1=log(T1);
  int span=N-lo;
  for(long long t=0;t<steps;t++){
    double T=exp(lt0+(lt1-lt0)*((double)t/(double)steps));
    int j=lo+rndint(span);
    long long d=0;
    { const int*p=aa+N+j;
      for(int k=1;k<N;k++){ int dk=-2*p[0]*(p[k]+p[-k]); d+=2LL*C[k]*dk+(long long)dk*dk; } }
    if(d<=0||rnd01()<exp(-(double)d/T)){ doflip(j); record(); }
    if((t&2047)==0 && now()>deadline) return;
  }
}

int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):30.0;
  double tailfrac=argc>2?atof(argv[2]):0.25;
  rs=(unsigned long long)(argc>3?atoll(argv[3]):999)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  memset(aa,0,sizeof(aa));
  double t0=now(), deadline=t0+budget;
  if(loadstr(BESTPATH)){ bestE=E; memcpy(best_a,aa+N,N*sizeof(int)); } else bestE=(long long)1<<62;
  fprintf(stderr,"start bestE=%lld\n",bestE);

  /* Phase 1: tail-SA over rotated Legendre heads */
  int primes[]={179,173,167,163,157,151,149,139,137,131,127,113,109,107,103,101,97,89,83,79,73,71,67,61};
  int np=sizeof(primes)/sizeof(int);
  int L[256];
  double p1deadline=t0+budget*tailfrac;
  long long starts=0;
  for(int ip=0;ip<np && now()<p1deadline;ip++){
    int p=primes[ip];
    if(p>=N) continue;
    for(int i=0;i<p;i++) L[i]=legsym(i,p);
    for(int r=0;r<p && now()<p1deadline;r++) for(int sgn=0;sgn<2 && now()<p1deadline;sgn++){
      int s=sgn?-1:1;
      for(int i=0;i<N;i++) aa[N+i]=s*L[(i+r)%p];
      computeE(); record();
      sa_range(p,150.0,2.0,4000,deadline);
      starts++;
    }
  }
  fprintf(stderr,"phase1 starts=%lld bestE=%lld t=%.1f\n",starts,bestE,now()-t0);

  /* Phase 2: local SA around best + ILS with random restarts */
  long long rounds=0;
  while(now()<deadline){
    int kind=(int)(rnd64()%4);
    if(kind==3){ for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1; computeE(); }
    else {
      loadbest();
      int q=1+rndint(6);
      for(int t=0;t<q;t++) doflip(rndint(N));
    }
    record(); descend();
    double rem=deadline-now();
    double share=rem>0.5?0.35:0.1;
    sa_range(0,120.0,1.0,400000,(double)(now()+rem*share>deadline?deadline:now()+rem*share));
    descend();
    rounds++;
  }
  fprintf(stderr,"phase2 rounds=%lld bestE=%lld\n",rounds,bestE);
  return 0;
}
