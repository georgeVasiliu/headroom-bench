#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define MAXW 200
static int n=N;
static int x[N+1];
static int kd[N+1], off[N+1];
static int *ps;
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int rndn(int k){ return (int)(rnd64()%(unsigned)k); }

static double J[MAXW][MAXW], h[MAXW], field[MAXW];
static int s[MAXW], bs[MAXW];

void setup(void){
  int tot=0;
  for(int d=1;d<=n;d++){ kd[d]=n/d; off[d]=tot; tot+=kd[d]; }
  ps=malloc(sizeof(int)*tot);
}
void recompute(void){
  E=0;
  for(int d=1;d<=n;d++){ int t=0,o=off[d]; long long f=0;
    for(int m=0;m<kd[d];m++){ t+=x[(m+1)*d]; ps[o+m]=t; f+=(long long)t*t; }
    E+=f; }
}
long long cost_of(int *xx){
  long long e=0;
  for(int d=1;d<=n;d++){ int t=0; for(int m=1;m<=kd[d];m++){ t+=xx[m*d]; e+=(long long)t*t; } }
  return e;
}
void save(const char*p){
  FILE*f=fopen(p,"w");
  for(int i=1;i<=n;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

/* optimise window [a,b] exactly as Ising subproblem; return improvement (>=0) */
long long window(int a,int b,int sweeps,int restarts){
  int w=b-a+1;
  memset(J,0,sizeof(double)*MAXW*MAXW);
  memset(h,0,sizeof(double)*MAXW);
  for(int d=1;d<=b;d++){
    int mstart=(a+d-1)/d, mend=b/d;
    if(mstart>mend) continue;
    int A = (mstart>=2)? ps[off[d]+mstart-2] : 0;
    int k=kd[d];
    int r=k-mend;
    long long Tsum=0;
    for(int i=mend+1;i<=k;i++) Tsum+=(long long)x[i*d]*(long long)(k-i+1);
    double Q=(double)r*(double)A+(double)Tsum;
    for(int j1=mstart;j1<=mend;j1++){
      int p1=j1*d-a;
      h[p1]+=2.0*(double)A*(double)(mend-j1+1)+2.0*Q;
      for(int j2=j1+1;j2<=mend;j2++){
        double wt=2.0*(double)(k-j2+1);
        J[p1][j2*d-a]+=wt;
        J[j2*d-a][p1]+=wt;
      }
    }
  }
  for(int i=0;i<w;i++) s[i]=x[a+i];
  double bestval=1e300; int gb[MAXW];
  for(int r=0;r<restarts;r++){
    if(r>0) for(int i=0;i<w;i++) s[i]=(rnd64()&1)?1:-1;
    for(int i=0;i<w;i++){
      double f=h[i];
      for(int j=0;j<w;j++) if(j!=i) f+=J[i][j]*(double)s[j];
      field[i]=f;
    }
    double cur=0;
    for(int i=0;i<w;i++){ cur+=h[i]*s[i]; for(int j=i+1;j<w;j++) cur+=J[i][j]*s[i]*s[j]; }
    double bv=cur; memcpy(bs,s,sizeof(int)*w);
    double T=2.5;
    for(int it=0;it<sweeps;it++){
      for(int q=0;q<w;q++){
        int i=rndn(w);
        double delta=-2.0*(double)s[i]*field[i];
        if(delta<0 || rndd()<exp(-delta/T)){
          s[i]=-s[i]; cur+=delta;
          for(int j=0;j<w;j++) if(j!=i) field[j]-=2.0*J[i][j]*(double)s[i];
          if(cur<bv-1e-9){ bv=cur; memcpy(bs,s,sizeof(int)*w); }
        }
      }
      T*=0.985; if(T<0.15) T=0.15;
    }
    if(bv<bestval){ bestval=bv; memcpy(gb,bs,sizeof(int)*w); }
    memcpy(s,bs,sizeof(int)*w);
  }
  memcpy(bs,gb,sizeof(int)*w);
  /* apply best found */
  int old[MAXW]; for(int i=0;i<w;i++) old[i]=x[a+i];
  int changed=0;
  for(int i=0;i<w;i++) if(x[a+i]!=bs[i]) changed++;
  if(!changed) return 0;
  for(int i=0;i<w;i++) x[a+i]=bs[i];
  long long newE=cost_of(x);
  if(newE<E){ long long imp=E-newE; E=newE; recompute(); return imp; }
  for(int i=0;i<w;i++) x[a+i]=old[i];
  return 0;
}

int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlim=argc>2?atof(argv[2]):10.0;
  int w=argc>3?atoi(argv[3]):24;
  int sweeps=argc>4?atoi(argv[4]):300;
  int restarts=argc>5?atoi(argv[5]):2;
  int step=argc>6?atoi(argv[6]):(w/2>0?w/2:1);
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<200;i++) rnd64();
  setup();
  FILE*f=fopen("/work/best.txt","r");
  if(!f){ printf("no best\n"); return 1; }
  char buf[4096]; size_t got=fread(buf,1,4000,f); fclose(f);
  int j=1;
  for(size_t i=0;i<got&&j<=n;i++){ if(buf[i]=='+') x[j++]=1; else if(buf[i]=='-') x[j++]=-1; }
  if(j!=n+1){ printf("bad read\n"); return 1; }
  recompute();
  memcpy(bestx,x,sizeof(x)); bestE=E;
  fprintf(stderr,"start E=%lld w=%d sweeps=%d restarts=%d step=%d\n",E,w,sweeps,restarts,step);
  clock_t t0=clock();
  int pass=0; long long totalImp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    pass++;
    long long impThisPass=0;
    for(int a=1;a<=n;a+=step){
      int b=a+w-1; if(b>n) b=n;
      if(b-a+1<4) continue;
      long long imp=window(a,b,sweeps,restarts);
      if(imp>0){
        impThisPass+=imp;
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save("/work/best.txt"); }
      }
      if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlim) break;
    }
    totalImp+=impThisPass;
    fprintf(stderr,"pass %d imp=%lld E=%lld best=%lld t=%.1f\n",pass,impThisPass,E,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
    if(impThisPass==0) break;
  }
  printf("FINAL E=%lld best=%lld passes=%d\n",E,bestE,pass);
  return 0;
}
