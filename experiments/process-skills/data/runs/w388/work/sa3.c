#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int off[N+1], nd[N+1];
static int *S;
static int ndiv[N+1], divs[N+1][32], tval[N+1][32];
static long long F;
static int bestx[N+1];
static long long bestE2;
static int mode=2;
static long long tab[201]; /* index s+100, clamp +-100 */

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndf(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int m){ return (int)(rnd()%(unsigned)m); }

static void build_tab(void){
  for(int s=-100;s<=100;s++){
    long long v;
    int a = s<0?-s:s;
    switch(mode){
      case 2: v=(long long)s*s; break;
      case 4: v=(long long)s*s*s*s; break;
      case 5: { long long p = a>2? a-2:0; v=(long long)s*s + 20*p*p; } break;
      case 6: { long long p = a>3? a-3:0; v=(long long)s*s + 20*p*p; } break;
      case 7: { long long p = a>2? a-2:0; v=20*p*p; } break;
      case 8: { long long p = a>3? a-3:0; v=20*p*p; } break;
      default: v=(long long)s*s;
    }
    tab[s+100]=v;
  }
}
static inline long long fv(int s){ if(s<-100)s=-100; if(s>100)s=100; return tab[s+100]; }

static void init_arrays(void){
  int tot=0;
  for(int d=1;d<=N;d++){ nd[d]=N/d; off[d]=tot; tot+=nd[d]+1; }
  S=malloc(sizeof(int)*(size_t)tot);
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0){ divs[i][ndiv[i]]=d; tval[i][ndiv[i]]=i/d; ndiv[i]++; } }
}

static long long evalF(void){
  long long e=0;
  for(int d=1;d<=N;d++){ int s=0; for(int m=1;m<=nd[d];m++){ s+=x[m*d]; S[off[d]+m]=s; e+=fv(s);} }
  F=e; return e;
}
static long long evalE2(void){
  long long e=0;
  for(int d=1;d<=N;d++){ int s=0; for(int m=1;m<=nd[d];m++){ s+=x[m*d]; e+=(long long)s*s; } }
  return e;
}

static inline long long flip_delta(int i){
  int dx=-2*x[i]; long long delta=0;
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q]; int o=off[d], nm=nd[d];
    for(int m=t;m<=nm;m++){ int v=S[o+m]; delta += fv(v+dx)-fv(v); }
  }
  return delta;
}
static inline void do_flip(int i){
  int dx=-2*x[i];
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q]; int o=off[d], nm=nd[d];
    for(int m=t;m<=nm;m++) S[o+m]+=dx;
  }
  x[i]=-x[i];
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double secs = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  if(!rs) rs=12345;
  const char*fn = argc>3?argv[3]:"best.txt";
  const char*in = argc>4?argv[4]:"";
  mode = argc>5?atoi(argv[5]):2;
  double T0 = argc>6?atof(argv[6]):5.0;
  double T1 = argc>7?atof(argv[7]):0.05;
  int blocks = argc>8?atoi(argv[8]):100;
  int reps = argc>9?atoi(argv[9]):2;
  int pk = argc>10?atoi(argv[10]):20;
  init_arrays(); build_tab();
  if(in[0]){
    FILE *f=fopen(in,"r"); if(f){int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f);} 
    for(int i=1;i<=N;i++) if(!x[i]) x[i]=(rnd()&1)?1:-1;
  } else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  evalF(); bestE2=evalE2(); memcpy(bestx,x,sizeof(x)); save(fn);
  clock_t t0=clock();
  long long iters=0; int rounds=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    rounds++;
    for(int b=0;b<blocks;b++){
      double frac=(double)b/blocks;
      double T=T0*pow((T1+1e-9)/T0,frac); long long th=(long long)T;
      for(int rep=0;rep<reps;rep++){
        for(int i=1;i<=N;i++){
          long long d=flip_delta(i);
          if(d<=th){ do_flip(i); F+=d; iters++; }
        }
      }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
    }
    /* polish with pure E2 (mode 2) greedy descent: rebuild tab for mode 2 */
    long long Fsave=F; int modeSave=mode;
    mode=2; build_tab(); evalF();
    int improved=1, passes=0;
    while(improved && passes<40){
      improved=0; passes++;
      for(int i=1;i<=N;i++){ long long d=flip_delta(i); if(d<0){ do_flip(i); F+=d; improved=1; } }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
    }
    long long e2=evalE2();
    if(e2<bestE2){ bestE2=e2; memcpy(bestx,x,sizeof(x)); save(fn);
      fprintf(stderr,"round %d NEW bestE2=%lld t=%.2f iters=%lld\n",rounds,bestE2,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
    }
    /* restore surrogate mode and perturb from best */
    mode=modeSave; build_tab(); F=Fsave;
    memcpy(x,bestx,sizeof(x)); evalF();
    int k=2+rndi(pk);
    for(int j=0;j<k;j++){ int i=1+rndi(N); do_flip(i); }
    evalF();
  }
  memcpy(x,bestx,sizeof(x)); save(fn);
  printf("bestE2=%lld score=%lld iters=%lld rounds=%d\n",bestE2,1000000000LL/bestE2,iters,rounds);
  return 0;
}
