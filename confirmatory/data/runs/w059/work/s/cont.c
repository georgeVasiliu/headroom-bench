#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 178
#define PN (3*N+8)
static int aa[PN]; static int C[N]; static long long E;
static int best_a[N]; static long long bestE; static const char*BESTPATH="/work/best.txt";
static double x[N], y[N], m1[N], m2[N];
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndu(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static inline double rndn(void){ double u1=rndu()+1e-12,u2=rndu(); return sqrt(-2*log(u1))*cos(6.283185307179586*u2);}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void computeE(void){ E=0; const int*a1=aa+N; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;} }
static void savebest(void){ FILE*f=fopen(BESTPATH,"w"); if(!f)return; for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void record(void){ if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();} }
static void loadbest(void){ memcpy(aa+N,best_a,N*sizeof(int)); computeE(); }
static int loadstr(const char*path){ FILE*f=fopen(path,"r"); if(!f)return 0; int n=0,ch;
  while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+') aa[N+n++]=1; else if(ch=='-') aa[N+n++]=-1; }
  fclose(f); if(n!=N)return 0; computeE(); return 1; }
static inline void all_deltas(int*d){ const int*p=aa+N; for(int j=0;j<N;j++)d[j]=0;
  for(int k=1;k<N;k++){ const int ck=C[k]; const int*pp=p+k,*pm=p-k;
    for(int j=0;j<N;j++){ int dk=-2*p[j]*(pp[j]+pm[j]); d[j]+=2*ck*dk+dk*dk; } } }
static inline void doflip(int j){ int*p=aa+N+j; int aj=p[0]; long long d=0;
  for(int k=1;k<N;k++){ int dk=-2*aj*(p[k]+p[-k]); d+=2LL*C[k]*dk+(long long)dk*dk; C[k]+=dk; }
  p[0]=-p[0]; E+=d; }
static void descend(void){ int D[N];
  for(;;){ all_deltas(D); int bj=-1,bd=0;
    for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return; doflip(bj); record(); } }
static double gradF(double*g){ /* F(x)=sum C_k(x)^2, g = dF/dx */
  static double Cc[N];
  for(int k=1;k<N;k++){ double c=0; for(int i=0;i+k<N;i++) c+=x[i]*x[i+k]; Cc[k]=c; }
  for(int i=0;i<N;i++) g[i]=0;
  for(int k=1;k<N;k++){ double c2=2*Cc[k]; if(c2==0) continue;
    for(int i=0;i+k<N;i++){ g[i]+=c2*x[i+k]; g[i+k]+=c2*x[i]; } }
  double F=0; for(int k=1;k<N;k++) F+=Cc[k]*Cc[k];
  return F;
}
static void lns_pass(int w,int stride){ int D[N]; int nwin=(N-w)/stride+1;
  for(int t=0;t<nwin;t++){ int i0=t*stride; if(i0+w>N)i0=N-w;
    long long local=E; int bestpat=0; int prevgray=0; int total=1<<w;
    for(int tt=1;tt<total;tt++){ int g=tt^(tt>>1); int diff=g^prevgray; int bit=__builtin_ctz(diff);
      doflip(i0+bit); prevgray=g; if(E<local){local=E;bestpat=g;} }
    int cur=prevgray, diff=cur^bestpat;
    while(diff){ int bit=__builtin_ctz(diff); doflip(i0+bit); diff&=diff-1; }
    record();
  }
  (void)D;
}
int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):10.0;
  rs=(unsigned long long)(argc>2?atoll(argv[2]):555)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  memset(aa,0,sizeof(aa));
  double deadline=now()+budget;
  if(loadstr(BESTPATH)){ bestE=E; memcpy(best_a,aa+N,N*sizeof(int)); } else bestE=(long long)1<<62;
  long long restarts=0; double bestF=1e18; long long bestRoundE=(long long)1<<62;
  while(now()<deadline){
    for(int i=0;i<N;i++){ y[i]=rndn(); m1[i]=0; m2[i]=0; }
    double betas[]={0.5,1,2,4,8,16,32};
    long long step=0;
    for(int bi=0;bi<7;bi++){
      double beta=betas[bi];
      int iters=(bi==6)?600:400;
      for(int it=0;it<iters;it++){
        step++;
        for(int i=0;i<N;i++) x[i]=tanh(beta*y[i]);
        double g[N]; double F=gradF(g);
        if(F<bestF) bestF=F;
        double lr=0.02/(1.0+step*0.0005);
        for(int i=0;i<N;i++){
          double gi=g[i]*beta*(1-x[i]*x[i]);
          m1[i]=0.9*m1[i]+0.1*gi; m2[i]=0.999*m2[i]+0.001*gi*gi;
          double mh=m1[i]/(1-pow(0.9,step)), vh=m2[i]/(1-pow(0.999,step));
          y[i]-=lr*mh/(sqrt(vh)+1e-8);
        }
        if(now()>deadline) break;
      }
      if(now()>deadline) break;
    }
    for(int i=0;i<N;i++) aa[N+i]= y[i]>0?1:-1;
    computeE();
    if(E<bestRoundE) bestRoundE=E;
    descend();
    lns_pass(14,7);
    descend();
    record();
    restarts++;
  }
  fprintf(stderr,"cont restarts=%lld bestF=%.1f bestRoundE=%lld bestE=%lld\n",restarts,bestF,bestRoundE,bestE);
  return 0;
}
