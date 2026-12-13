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
static const char *BESTPATH = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}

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
static inline long long delta2(int j,int k){
  const int *p=aa+N;
  int aj=p[j], ak=p[k], m0=k>j?k-j:j-k;
  long long d=0;
  for(int m=1;m<N;m++){
    int s1=p[j+m]+p[j-m];   /* padded zeros outside */
    int s2=p[k+m]+p[k-m];
    int Dm=-2*aj*s1-2*ak*s2;
    if(m==m0) Dm+=4*aj*ak;
    d+=2LL*C[m]*Dm+(long long)Dm*Dm;
  }
  return d;
}
static void savebest(void){
  FILE*f=fopen(BESTPATH,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void record(void){ if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();} }
static void loadbest(void){ memcpy(aa+N,best_a,N*sizeof(int)); computeE(); }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void descend(void){
  for(;;){
    all_deltas(D);
    int bj=-1,bd=0;
    for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return;
    doflip(bj); record();
  }
}
/* best improving 2-flip move; returns delta (0 if none) */
static long long best_pair(int *bj_,int *bk_){
  long long bd=0; *bj_=-1; *bk_=-1;
  for(int j=0;j<N;j++) for(int k=j+1;k<N;k++){
    long long d=delta2(j,k);
    if(d<bd){bd=d;*bj_=j;*bk_=k;}
  }
  return bd;
}
static void rndinit(void){ for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1; computeE(); }
static int loadstr(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  char buf[4096]; int n=0; int ch;
  while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+') aa[N+n++]=1; else if(ch=='-') aa[N+n++]=-1; }
  fclose(f);
  if(n!=N) return 0;
  computeE(); return 1;
}

int main(int argc,char**argv){
  const char*mode=argc>1?argv[1]:"d2";
  double budget=argc>2?atof(argv[2]):10.0;
  rs=(unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  bestE=(long long)1<<62; memset(aa,0,sizeof(aa));
  double deadline=now()+budget;
  long long iters=0, runs=0;

  if(strcmp(mode,"d2")==0){
    /* ILS with 2-flip moves at 1-opt local optima */
    while(now()<deadline){
      if(runs==0 && loadstr("/work/s/structbest.txt")) {}
      else if(runs%3==0 && bestE<((long long)1<<61)){ loadbest(); int q=2+rndint(5); for(int t=0;t<q;t++) doflip(rndint(N)); }
      else rndinit();
      record(); descend();
      long long cur=E;
      int stall=0;
      while(now()<deadline && stall<60){
        int j,k; long long d=best_pair(&j,&k);
        if(j<0){ /* random 2-flip */
          j=rndint(N); do{ k=rndint(N); }while(k==j);
        } else { doflip(j); doflip(k); }
        descend();
        if(E<cur){ cur=E; stall=0; } else { stall++; }
        iters++;
        if(stall>0 && E>cur+150){ loadbest(); descend(); cur=E; }
      }
      runs++;
    }
  } else if(strcmp(mode,"sa2")==0){
    double T0=argc>4?atof(argv[4]):500.0, T1=argc>5?atof(argv[5]):20.0;
    long long steps=argc>6?atoll(argv[6]):2000000;
    while(now()<deadline){
      if(runs%2==0 && bestE<((long long)1<<61)) loadbest(); else rndinit();
      record();
      double lt0=log(T0), lt1=log(T1);
      for(long long t=0;t<steps;t++){
        double T=exp(lt0+(lt1-lt0)*((double)t/(double)steps));
        int j=rndint(N); int k=rndint(N);
        if(j==k) continue;
        long long d=delta2(j,k);
        if(d<=0||rnd01()<exp(-(double)d/T)){ doflip(j); doflip(k); record(); }
        iters++;
        if((t&1023)==0 && now()>deadline) break;
      }
      runs++;
    }
  }
  fprintf(stderr,"%s runs=%lld iters=%lld bestE=%lld\n",mode,runs,iters,bestE);
  return 0;
}
