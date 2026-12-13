#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 178
#define M 512
#define PN (3*N+8)
static int aa[PN]; static int C[N]; static int D[N]; static long long E;
static int best_a[N]; static long long bestE; static const char*BESTPATH="/work/best.txt";
static double cs[M][M], sn[M][M];
static double ar[M], ai[M], br[M], xa[M];
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndu(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0);}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void computeE(void){ E=0; const int*a1=aa+N; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a1[i]*a1[i+k];C[k]=c;E+=(long long)c*c;} }
static void savebest(void){ FILE*f=fopen(BESTPATH,"w"); if(!f)return; for(int i=0;i<N;i++) fputc(aa[N+i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void record(void){ if(E<bestE){bestE=E;memcpy(best_a,aa+N,N*sizeof(int)); savebest();} }
static int loadstr(const char*path){ FILE*f=fopen(path,"r"); if(!f)return 0; int n=0,ch;
  while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+') aa[N+n++]=1; else if(ch=='-') aa[N+n++]=-1; }
  fclose(f); if(n!=N)return 0; computeE(); return 1; }
static inline void all_deltas(int*d){ const int*p=aa+N; for(int j=0;j<N;j++)d[j]=0;
  for(int k=1;k<N;k++){ const int ck=C[k]; const int*pp=p+k,*pm=p-k;
    for(int j=0;j<N;j++){ int dk=-2*p[j]*(pp[j]+pm[j]); d[j]+=2*ck*dk+dk*dk; } } }
static inline void doflip(int j){ int*p=aa+N+j; int aj=p[0]; long long d=0;
  for(int k=1;k<N;k++){ int dk=-2*aj*(p[k]+p[-k]); d+=2LL*C[k]*dk+(long long)dk*dk; C[k]+=dk; }
  p[0]=-p[0]; E+=d; }
static void descend(void){ for(;;){ all_deltas(D); int bj=-1,bd=0;
    for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return; doflip(bj); record(); } }
static void lns_pass(int w,int stride){ int nwin=(N-w)/stride+1;
  for(int t=0;t<nwin;t++){ int i0=t*stride; if(i0+w>N)i0=N-w;
    long long local=E; int bestpat=0; int prevgray=0; int total=1<<w;
    for(int tt=1;tt<total;tt++){ int g=tt^(tt>>1); int diff=g^prevgray; int bit=__builtin_ctz(diff);
      doflip(i0+bit); prevgray=g; if(E<local){local=E;bestpat=g;} }
    int cur=prevgray,diff=cur^bestpat;
    while(diff){ int bit=__builtin_ctz(diff); doflip(i0+bit); diff&=diff-1; }
    record(); } }

int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):10.0;
  int iters=argc>2?atoi(argv[2]):200;
  rs=(unsigned long long)(argc>3?atoll(argv[3]):31337)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  memset(aa,0,sizeof(aa));
  double deadline=now()+budget;
  if(loadstr(BESTPATH)){ bestE=E; memcpy(best_a,aa+N,N*sizeof(int)); } else bestE=(long long)1<<62;
  for(int j=0;j<M;j++) for(int i=0;i<M;i++){ double t=2.0*M_PI*((double)((long long)j*i%M))/M; cs[j][i]=cos(t); sn[j][i]=sin(t); }
  double target=sqrt((double)N);
  long long restarts=0; long long bestGs=(long long)1<<62;
  while(now()<deadline){
    for(int i=0;i<M;i++) xa[i]=0;
    for(int i=0;i<N;i++){ aa[N+i]=(rnd64()&1)?1:-1; xa[i]=aa[N+i]; }
    long long mybest=(long long)1<<62; int mypat[N];
    for(int it=0;it<iters;it++){
      /* forward DFT of xa */
      for(int j=0;j<M;j++){
        double re=0,im=0; const double*cj=cs[j]; const double*sj=sn[j];
        for(int i=0;i<M;i++){ re+=xa[i]*cj[i]; im-=xa[i]*sj[i]; }
        double mag=sqrt(re*re+im*im);
        if(mag<1e-9){ ar[j]=re; ai[j]=im; }
        else { double sc=target/mag; ar[j]=re*sc; ai[j]=im*sc; }
      }
      /* inverse DFT (real part) */
      for(int i=0;i<M;i++){
        double s=0; for(int j=0;j<M;j++) s+=ar[j]*cs[j][i]-ai[j]*sn[j][i];
        br[i]=s/M;
      }
      /* project to binary on support */
      for(int i=0;i<N;i++){ int v= br[i]>0?1:-1; aa[N+i]=v; xa[i]=v; }
      computeE();
      if(E<mybest){ mybest=E; memcpy(mypat,aa+N,N*sizeof(int)); }
      if(now()>deadline) break;
    }
    if(mybest<bestGs) bestGs=mybest;
    memcpy(aa+N,mypat,N*sizeof(int)); computeE(); record();
    descend(); lns_pass(14,7); descend();
    record();
    restarts++;
  }
  fprintf(stderr,"gs restarts=%lld bestGs=%lld bestE=%lld\n",restarts,bestGs,bestE);
  return 0;
}
