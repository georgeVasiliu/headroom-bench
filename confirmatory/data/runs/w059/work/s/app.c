#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 178
#define PN (3*N+8)
static int aa[PN]; static int C[N]; static int D[N]; static long long E;
static int best_a[N]; static long long bestE; static const char*BESTPATH="/work/best.txt";
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}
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
static void descend_range(int lo){ for(;;){ all_deltas(D); int bj=-1,bd=0;
    for(int j=lo;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;}
    if(bj<0) return; doflip(bj); record(); } }
static void lns_range(int lo,int w,int stride){ int nwin=(N-lo-w)/stride+1; if(nwin<1) return;
  for(int t=0;t<nwin;t++){ int i0=lo+t*stride; if(i0+w>N)i0=N-w;
    long long local=E; int bestpat=0; int prevgray=0; int total=1<<w;
    for(int tt=1;tt<total;tt++){ int g=tt^(tt>>1); int diff=g^prevgray; int bit=__builtin_ctz(diff);
      doflip(i0+bit); prevgray=g; if(E<local){local=E;bestpat=g;} }
    int cur=prevgray,diff=cur^bestpat;
    while(diff){ int bit=__builtin_ctz(diff); doflip(i0+bit); diff&=diff-1; }
    record(); } }
static int legsym(int i,int p){ if(i==0)return 1; long long b=i%p,e=(p-1)/2,res=1;
  while(e){ if(e&1)res=res*b%p; b=b*b%p; e>>=1; } return (res==1)?1:-1; }
int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):10.0;
  int w=argc>2?atoi(argv[2]):14;
  rs=(unsigned long long)(argc>3?atoll(argv[3]):777)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  memset(aa,0,sizeof(aa));
  double deadline=now()+budget;
  if(loadstr(BESTPATH)){ bestE=E; memcpy(best_a,aa+N,N*sizeof(int)); } else bestE=(long long)1<<62;
  int primes[]={173,167,163,157,151,149,139,137,131,127,113,109,107,103,101,97,89};
  int np=sizeof(primes)/sizeof(int);
  int L[256]; long long starts=0;
  for(int ip=0;ip<np && now()<deadline;ip++){
    int p=primes[ip];
    for(int i=0;i<p;i++) L[i]=legsym(i,p);
    for(int r=0;r<p && now()<deadline;r++) for(int sgn=0;sgn<2 && now()<deadline;sgn++){
      int s=sgn?-1:1;
      for(int i=0;i<N;i++) aa[N+i]=s*L[(i+r)%p];
      computeE(); record();
      descend_range(p);
      lns_range(p,w,w/2);
      descend_range(p);
      starts++;
    }
  }
  fprintf(stderr,"app starts=%lld bestE=%lld\n",starts,bestE);
  return 0;
}
