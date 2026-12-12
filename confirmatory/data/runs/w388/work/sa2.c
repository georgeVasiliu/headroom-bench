#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int off[N+1], nd[N+1];
static int *S, *T;
static int ndiv[N+1], divs[N+1][32], tval[N+1][32];
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndf(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void init_arrays(void){
  int tot=0;
  for(int d=1;d<=N;d++){ nd[d]=N/d; off[d]=tot; tot+=nd[d]+1; }
  S=malloc(sizeof(int)*(size_t)tot); T=malloc(sizeof(int)*(size_t)tot);
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0){ divs[i][ndiv[i]]=d; tval[i][ndiv[i]]=i/d; ndiv[i]++; } }
}

static long long full_recompute(void){
  long long e=0;
  for(int d=1;d<=N;d++){
    int s=0,acc=0;
    for(int m=1;m<=nd[d];m++){ s+=x[m*d]; S[off[d]+m]=s; }
    for(int m=nd[d];m>=1;m--){ acc+=S[off[d]+m]; T[off[d]+m]=acc; }
    for(int m=1;m<=nd[d];m++) e += (long long)S[off[d]+m]*S[off[d]+m];
  }
  E=e; return e;
}

static inline long long flip_delta(int i){
  int dx=-2*x[i]; long long delta=0;
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q];
    delta += 2LL*dx*T[off[d]+t] + (long long)dx*dx*(nd[d]-t+1);
  }
  return delta;
}
static inline void do_flip(int i){
  int dx=-2*x[i];
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q]; int o=off[d], nm=nd[d];
    int acc=0;
    for(int m=nm;m>=t;m--){ acc+=dx; T[o+m]+=acc; S[o+m]+=dx; }
    int c=dx*(nm-t+1);
    for(int m=1;m<t;m++) T[o+m]+=c;
  }
  x[i]=-x[i];
}

static void save(const char *fn){
  FILE *f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double secs = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(!rs) rs=12345;
  const char *fn = argc>3?argv[3]:"best.txt";
  const char *in = argc>4?argv[4]:"";
  double T0 = argc>5?atof(argv[5]):150.0;
  double T1 = argc>6?atof(argv[6]):0.1;
  int blocks = argc>7?atoi(argv[7]):100;
  int reps = argc>8?atoi(argv[8]):6;
  init_arrays();
  if(in[0]){
    FILE *f=fopen(in,"r"); if(f){ int c,i=1; while((c=fgetc(f))!=EOF && i<=N){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1; } fclose(f);} 
    for(int i=1;i<=N;i++) if(!x[i]) x[i]= (rnd()&1)?1:-1;
  } else {
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  }
  bestE = full_recompute();
  memcpy(bestx,x,sizeof(x));
  clock_t t0=clock();
  long long iters=0;
  int rounds=0;
  while(1){
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    for(int b=0;b<blocks && (double)(clock()-t0)/CLOCKS_PER_SEC<=secs;b++){
      double frac=(double)b/blocks;
      double T=T0*pow(T1/T0,frac);
      double invT=1.0/T;
      for(int rep=0;rep<reps;rep++){
        for(int i=1;i<=N;i++){
          long long d=flip_delta(i);
          if(d<=0 || rndf() < exp(-(double)d*invT)){ do_flip(i); E+=d; iters++; }
        }
      }
    }
    int improved=1;
    while(improved){
      improved=0;
      for(int i=1;i<=N;i++){
        long long d=flip_delta(i);
        if(d<0){ do_flip(i); E+=d; improved=1; iters++; }
      }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
    }
    rounds++;
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(fn); }
    fprintf(stderr,"round %d E=%lld best=%lld iters=%lld t=%.2f\n",rounds,E,bestE,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
    memcpy(x,bestx,sizeof(x));
    full_recompute();
    int k = 4 + (int)(rnd()%60);
    for(int j=0;j<k;j++){ int i=1+(int)(rnd()%N); do_flip(i); }
    E=full_recompute();
  }
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(fn); }
  memcpy(x,bestx,sizeof(x));
  save(fn);
  printf("best E=%lld score=%lld iters=%lld rounds=%d\n",bestE,1000000000LL/bestE,iters,rounds);
  return 0;
}
