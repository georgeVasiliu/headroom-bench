#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define MAXW 26
static int n=N;
static int x[N+1];
static int kd[N+1], off[N+1];
static int *ps;
static long long E;
static int bestx[N+1];
static long long bestE;

static double J[MAXW][MAXW], h[MAXW], field[MAXW];
static int s[MAXW];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int k){ return (int)(rnd64()%(unsigned)k); }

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

long long window(int a,int b){
  int w=b-a+1;
  memset(J,0,sizeof(double)*MAXW*MAXW);
  memset(h,0,sizeof(double)*MAXW);
  for(int d=1;d<=b;d++){
    int mstart=(a+d-1)/d, mend=b/d;
    if(mstart>mend) continue;
    int A=(mstart>=2)?ps[off[d]+mstart-2]:0;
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
        J[p1][j2*d-a]+=wt; J[j2*d-a][p1]+=wt;
      }
    }
  }
  for(int i=0;i<w;i++) s[i]=x[a+i];
  // current objective
  double cur=0;
  for(int i=0;i<w;i++) cur+=h[i]*s[i];
  for(int i=0;i<w;i++) for(int j=i+1;j<w;j++) cur+=J[i][j]*s[i]*s[j];
  for(int i=0;i<w;i++){ double f=h[i]; for(int j=0;j<w;j++) if(j!=i) f+=J[i][j]*s[j]; field[i]=f; }
  double bv=cur; int bs[MAXW]; memcpy(bs,s,sizeof(int)*w);
  // gray code enumeration
  long long tot=1LL<<w;
  for(long long g=1; g<tot; g++){
    int bit=__builtin_ctzll(g);
    double delta=-2.0*(double)s[bit]*field[bit];
    s[bit]=-s[bit]; cur+=delta;
    for(int j=0;j<w;j++) if(j!=bit) field[j]-=2.0*J[bit][j]*(double)s[bit];
    if(cur<bv-1e-9){ bv=cur; memcpy(bs,s,sizeof(int)*w); }
  }
  int changed=0; for(int i=0;i<w;i++) if(x[a+i]!=bs[i]) changed++;
  if(!changed) return 0;
  int old[MAXW]; memcpy(old,s,sizeof(int)*w);
  for(int i=0;i<w;i++) x[a+i]=bs[i];
  long long newE=cost_of(x);
  if(newE<E){ long long imp=E-newE; E=newE; recompute(); return imp; }
  for(int i=0;i<w;i++) x[a+i]=old[i];
  return 0;
}

int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlim=argc>2?atof(argv[2]):10.0;
  int w=argc>3?atoi(argv[3]):18;
  int step=argc>4?atoi(argv[4]):(w/2>0?w/2:1);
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
  fprintf(stderr,"start E=%lld w=%d step=%d\n",E,w,step);
  clock_t t0=clock();
  int pass=0;
  while(1){
    pass++;
    long long impThisPass=0;
    int off0 = rndn(step);
    for(int a=1+off0;a<=n;a+=step){
      int b=a+w-1; if(b>n) b=n;
      if(b-a+1<8) continue;
      long long imp=window(a,b);
      if(imp>0){ impThisPass+=imp; if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save("/work/best.txt"); } }
      if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlim) break;
    }
    fprintf(stderr,"pass %d imp=%lld E=%lld t=%.2f\n",pass,impThisPass,E,(double)(clock()-t0)/CLOCKS_PER_SEC);
    if(impThisPass==0) break;
    if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlim) break;
  }
  printf("FINAL E=%lld passes=%d\n",E,pass);
  return 0;
}
