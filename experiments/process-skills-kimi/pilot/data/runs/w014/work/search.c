#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>

#define N 178
typedef struct { int8_t s[N]; int16_t c[N]; int E; } State;
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t rnd64(){ uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; return rngstate=x; }
static inline uint32_t rnd(uint32_t n){ return (uint32_t)((rnd64()>>32)*(uint64_t)n>>32); }
static double nowsec(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static void calc(State *a){
  a->E=0; a->c[0]=0;
  for(int k=1;k<N;k++){ int z=0; for(int i=0;i<N-k;i++) z+=a->s[i]*a->s[i+k]; a->c[k]=z; a->E+=z*z; }
}
static inline int delta(const State *a,int p){
  int de=0, sp=a->s[p];
  for(int k=1;k<N;k++){
    int t=0;
    if(p>=k) t+=a->s[p-k];
    if(p+k<N) t+=a->s[p+k];
    t*=sp;
    de += -4*a->c[k]*t + 4*t*t;
  }
  return de;
}
static inline void flip(State *a,int p,int de){
  int sp=a->s[p];
  for(int k=1;k<N;k++){
    int t=0;
    if(p>=k) t+=a->s[p-k];
    if(p+k<N) t+=a->s[p+k];
    a->c[k]-=2*sp*t;
  }
  a->s[p]=-sp; a->E+=de;
}
static void randomize(State *a){ for(int i=0;i<N;i++) a->s[i]=(rnd64()&1)?1:-1; calc(a); }
static int globalbest=0x7fffffff; static int8_t bests[N]; static double start,limit; static const char *outfile;
static void record(State *a, long long iter){
  if(a->E<globalbest){
    globalbest=a->E; memcpy(bests,a->s,N);
    char tmp[256]; snprintf(tmp,sizeof(tmp),"%s.tmp",outfile);
    FILE *f=fopen(tmp,"w"); if(f){ for(int i=0;i<N;i++) fputc(a->s[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename(tmp,outfile); }
    printf("BEST E %d F %.9f iter %lld time %.3f\n",a->E,N*N/(2.0*a->E),iter,nowsec()-start); fflush(stdout);
  }
}
static void descent(State *a){
  for(;;){ int bd=0,bp=-1; for(int p=0;p<N;p++){int d=delta(a,p); if(d<bd){bd=d;bp=p;}} if(bp<0)break; flip(a,bp,bd); }
}
static void run_sa(){
  State a; long long it=0; int run=0;
  // Multiple geometric anneals. Temperatures are in exact energy units.
  const int block=2048, blocks=1200;
  static float prob[65][1025]; // delta is a multiple of 8 in the interior; generic fallback below
  while(nowsec()-start<limit){
    randomize(&a); run++;
    for(int b=0;b<blocks && nowsec()-start<limit;b++){
      double frac=(double)b/(blocks-1);
      double T=20.0*pow(0.025/20.0,frac);
      // Reheating cycles in the last part of long runs are handled by restarts.
      for(int j=0;j<block;j++){
        int p=rnd(N), d=delta(&a,p); it++;
        if(d<=0 || (d<8192 && (rnd64()>>11)*(1.0/9007199254740992.0)<exp(-d/T))) flip(&a,p,d);
        if(a.E<globalbest) record(&a,it);
      }
    }
    descent(&a); record(&a,it);
  }
}
static void run_salong(double T0,double T1){
  State a; long long it=0; randomize(&a); record(&a,it);
  const int block=2048;
  while(nowsec()-start<limit){
    double frac=(nowsec()-start)/limit;
    double T=T0*pow(T1/T0,frac);
    for(int j=0;j<block;j++){
      int p=rnd(N), d=delta(&a,p); it++;
      if(d<=0 || (rnd64()>>11)*(1.0/9007199254740992.0)<exp(-d/T)) flip(&a,p,d);
      if(a.E<globalbest) record(&a,it);
    }
  }
  descent(&a); record(&a,it);
}
typedef struct {int n,p[2];} Group;
static Group gr[90];
static void init_groups(){
  for(int l=0;l<=88;l++){int d=88-l;gr[l].n=d?2:1;gr[l].p[0]=l;gr[l].p[1]=88+d;}
  gr[89].n=1;gr[89].p[0]=177;
}
static void skew_randomize(State *a){
  init_groups();
  for(int l=0;l<=88;l++){int x=(rnd64()&1)?1:-1,d=88-l;a->s[l]=x;if(d)a->s[88+d]=(d&1)?-x:x;}
  a->s[177]=(rnd64()&1)?1:-1; calc(a);
}
static inline int gdelta(const State *a,const Group *g){
  int de=0,p=g->p[0],q=g->n==2?g->p[1]:-1000;
  for(int k=1;k<N;k++){
    int t=0;
    if(p>=k && p-k!=q)t+=a->s[p-k]*a->s[p];
    if(p+k<N && p+k!=q)t+=a->s[p]*a->s[p+k];
    if(g->n==2){
      if(q>=k && q-k!=p)t+=a->s[q-k]*a->s[q];
      if(q+k<N && q+k!=p)t+=a->s[q]*a->s[q+k];
    }
    de += -4*a->c[k]*t+4*t*t;
  }
  return de;
}
static inline void gflip(State *a,const Group *g,int de){
  int p=g->p[0],q=g->n==2?g->p[1]:-1000;
  for(int k=1;k<N;k++){
    int t=0;
    if(p>=k && p-k!=q)t+=a->s[p-k]*a->s[p];
    if(p+k<N && p+k!=q)t+=a->s[p]*a->s[p+k];
    if(g->n==2){
      if(q>=k && q-k!=p)t+=a->s[q-k]*a->s[q];
      if(q+k<N && q+k!=p)t+=a->s[q]*a->s[q+k];
    }
    a->c[k]-=2*t;
  }
  a->s[p]=-a->s[p];if(g->n==2)a->s[q]=-a->s[q];a->E+=de;
}
static void skew_descent(State *a){
  for(;;){int bd=0,bv=-1;for(int v=0;v<90;v++){int d=gdelta(a,&gr[v]);if(d<bd){bd=d;bv=v;}}if(bv<0)break;gflip(a,&gr[bv],bd);}
}
static void run_skew(double T0,double T1){
  State a;long long it=0;const int block=1024;skew_randomize(&a);record(&a,it);
  while(nowsec()-start<limit){
    double frac=(nowsec()-start)/limit,T=T0*pow(T1/T0,frac);
    for(int j=0;j<block;j++){
      int v=rnd(90),d=gdelta(&a,&gr[v]);it++;
      if(d<=0 || (rnd64()>>11)*(1.0/9007199254740992.0)<exp(-d/T))gflip(&a,&gr[v],d);
      if(a.E<globalbest)record(&a,it);
    }
  }
  skew_descent(&a);record(&a,it);
}
static int load_state(State *a,const char *path){
  FILE *f=fopen(path,"r");if(!f)return 0;char ch;int n=0;while((ch=fgetc(f))!=EOF&&n<N){if(ch=='+'||ch=='-')a->s[n++]=ch=='+'?1:-1;}fclose(f);if(n<N)return 0;calc(a);globalbest=a->E;memcpy(bests,a->s,N);return 1;
}
static void run_skewtabu(const char *init,int tenure){
  State a;int tabu[90];long long it=0;init_groups();
  if(!load_state(&a,init))skew_randomize(&a);record(&a,it);
  int z=0,lastimp=0,localbest=a.E;memset(tabu,0,sizeof(tabu));
  while(nowsec()-start<limit){
    z++;int bd=0x7fffffff,bv=-1,nt=0;it++;
    for(int v=0;v<90;v++){
      int d=gdelta(&a,&gr[v]);
      if(tabu[v]>z && a.E+d>=globalbest)continue;
      if(d<bd){bd=d;bv=v;nt=1;}else if(d==bd&&rnd(++nt)==0)bv=v;
    }
    if(bv<0)continue;gflip(&a,&gr[bv],bd);tabu[bv]=z+tenure+rnd(tenure+1);
    if(a.E<localbest){localbest=a.E;lastimp=z;}record(&a,it);
    if(z-lastimp>15000){load_state(&a,init);memset(tabu,0,sizeof(tabu));z=0;lastimp=0;localbest=a.E;}
  }
}
static void run_skewils(const char *init){
  State a,inc;long long it=0;init_groups();if(!load_state(&a,init))skew_randomize(&a);skew_descent(&a);record(&a,it);inc=a;
  while(nowsec()-start<limit){
    a=inc;int q=1+rnd(9);for(int j=0;j<q;j++){int v=rnd(90),d=gdelta(&a,&gr[v]);gflip(&a,&gr[v],d);}
    skew_descent(&a);it++;record(&a,it);
    if(a.E<=inc.E || rnd(10000)<2)inc=a;
    if(it%5000==0){load_state(&inc,outfile);if(!inc.E)inc=a;}
  }
}
static void run_reheat(const char *init,double T0){
  State a;long long it=0;init_groups();load_state(&a,init);record(&a,it);const int moves=400000,block=1024;
  while(nowsec()-start<limit){
    load_state(&a,outfile);
    for(int m=0;m<moves&&nowsec()-start<limit;m+=block){
      double T=T0*pow(0.05/T0,(double)m/moves);
      for(int j=0;j<block;j++){int v=rnd(90),d=gdelta(&a,&gr[v]);it++;if(d<=0||(rnd64()>>11)*(1.0/9007199254740992.0)<exp(-d/T))gflip(&a,&gr[v],d);if(a.E<globalbest)record(&a,it);}
    }
    skew_descent(&a);record(&a,it);
  }
}
static void run_tabu(int tenure){
  State a; int tabu[N]; long long it=0; int run=0;
  while(nowsec()-start<limit){
    randomize(&a); memset(tabu,0,sizeof(tabu)); run++;
    int lastimp=0, localbest=a.E; int maxit=200000;
    for(int z=1;z<=maxit && nowsec()-start<limit;z++){
      int bd=0x7fffffff,bp=-1,nt=0; it++;
      for(int p=0;p<N;p++){
        int d=delta(&a,p);
        if(tabu[p]>z && a.E+d>=globalbest) continue;
        if(d<bd){bd=d;bp=p;nt=1;} else if(d==bd && rnd(++nt)==0) bp=p;
      }
      if(bp<0) continue;
      flip(&a,bp,bd); tabu[bp]=z+tenure+(int)rnd(tenure/2+1);
      if(a.E<localbest){localbest=a.E;lastimp=z;}
      record(&a,it);
      if(z-lastimp>20000) break;
    }
  }
}
static void run_fulltabu(const char *init,int tenure){
  State a;int tabu[N];long long it=0;if(!load_state(&a,init)){randomize(&a);}record(&a,it);
  int z=0,lastimp=0,localbest=a.E;memset(tabu,0,sizeof(tabu));
  while(nowsec()-start<limit){
    z++;int bd=0x7fffffff,bp=-1,nt=0;it++;
    for(int p=0;p<N;p++){int d=delta(&a,p);if(tabu[p]>z&&a.E+d>=globalbest)continue;if(d<bd){bd=d;bp=p;nt=1;}else if(d==bd&&rnd(++nt)==0)bp=p;}
    if(bp<0)continue;flip(&a,bp,bd);tabu[bp]=z+tenure+rnd(tenure+1);
    if(a.E<localbest){localbest=a.E;lastimp=z;}record(&a,it);
    if(z-lastimp>15000){load_state(&a,outfile);for(int j=0;j<8;j++){int p=rnd(N),d=delta(&a,p);flip(&a,p,d);}memset(tabu,0,sizeof(tabu));z=0;lastimp=0;localbest=a.E;}
  }
}
static Group allg[268];
static void run_combotabu(const char *init,int tenure){
  State a;int tabu[268];long long it=0;init_groups();for(int i=0;i<90;i++)allg[i]=gr[i];for(int p=0;p<N;p++){allg[90+p].n=1;allg[90+p].p[0]=p;}
  if(!load_state(&a,init))skew_randomize(&a);record(&a,it);int z=0,lastimp=0,localbest=a.E;memset(tabu,0,sizeof(tabu));
  while(nowsec()-start<limit){
    z++;int bd=0x7fffffff,bv=-1,nt=0;it++;
    for(int v=0;v<268;v++){int d=gdelta(&a,&allg[v]);if(tabu[v]>z&&a.E+d>=globalbest)continue;if(d<bd){bd=d;bv=v;nt=1;}else if(d==bd&&rnd(++nt)==0)bv=v;}
    if(bv<0)continue;gflip(&a,&allg[bv],bd);tabu[bv]=z+tenure+rnd(tenure+1);
    if(a.E<localbest){localbest=a.E;lastimp=z;}record(&a,it);
    if(z-lastimp>12000){load_state(&a,outfile);memset(tabu,0,sizeof(tabu));z=0;lastimp=0;localbest=a.E;}
  }
}
static void run_ils(){
  State a,inc; long long it=0; int run=0;
  randomize(&a); descent(&a); inc=a; record(&a,it);
  while(nowsec()-start<limit){
    a=inc; int q=2+rnd(8);
    for(int j=0;j<q;j++){int p=rnd(N),d=delta(&a,p);flip(&a,p,d);}
    descent(&a); it++;
    if(a.E<=inc.E || rnd(1000)<2) inc=a;
    record(&a,it);
    if(++run%2000==0 && inc.E>globalbest){randomize(&inc);descent(&inc);}
  }
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: %s seconds seed output [sa|tabu|ils] [tenure]\n",argv[0]);return 2;}
  limit=atof(argv[1]); rngstate=strtoull(argv[2],0,10)*0x9e3779b97f4a7c15ULL+1; outfile=argv[3];
  const char *mode=argc>4?argv[4]:"sa"; int tenure=argc>5?atoi(argv[5]):20;
  start=nowsec();
  if(!strcmp(mode,"combotabu"))run_combotabu(argc>5?argv[5]:outfile,argc>6?atoi(argv[6]):12); else if(!strcmp(mode,"fulltabu"))run_fulltabu(argc>5?argv[5]:outfile,argc>6?atoi(argv[6]):15); else if(!strcmp(mode,"skewtabu"))run_skewtabu(argc>5?argv[5]:outfile,argc>6?atoi(argv[6]):10); else if(!strcmp(mode,"skewils"))run_skewils(argc>5?argv[5]:outfile); else if(!strcmp(mode,"reheat"))run_reheat(argc>5?argv[5]:outfile,argc>6?atof(argv[6]):20); else if(!strcmp(mode,"skew"))run_skew(argc>5?atof(argv[5]):500,argc>6?atof(argv[6]):0.2); else if(!strcmp(mode,"salong"))run_salong(argc>5?atof(argv[5]):500,argc>6?atof(argv[6]):0.2); else if(!strcmp(mode,"sa"))run_sa(); else if(!strcmp(mode,"tabu"))run_tabu(tenure); else run_ils();
  fprintf(stderr,"done best %d\n",globalbest); return 0;
}
