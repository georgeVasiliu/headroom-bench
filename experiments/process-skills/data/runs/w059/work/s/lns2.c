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
    for(int j=0;j<N;j++){ int dk=-2*p[j]*(pp[j]+pm[j]); d[j]+=2*ck*dk+dk*dk; }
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
/* exhaustive optimization of window [i0,i0+w) */
static long long opt_window(int i0,int w){
  long long local=E; int bestpat=0;
  int prevgray=0;
  int total=1<<w;
  for(int t=1;t<total;t++){
    int g=t^(t>>1);
    int diff=g^prevgray;
    int bit=__builtin_ctz(diff);
    doflip(i0+bit);
    prevgray=g;
    if(E<local){ local=E; bestpat=g; }
  }
  /* current pattern is prevgray; move to bestpat */
  int cur=prevgray;
  int diff=cur^bestpat;
  while(diff){
    int bit=__builtin_ctz(diff);
    doflip(i0+bit);
    diff&=diff-1;
  }
  return E;
}

int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):15.0;
  int w=argc>2?atoi(argv[2]):14;
  int stride=argc>3?atoi(argv[3]):7;
  rs=(unsigned long long)(argc>4?atoll(argv[4]):424242)*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd64();
  memset(aa,0,sizeof(aa));
  double deadline=now()+budget;
  int mode=argc>5?atoi(argv[5]):0;
  if(loadstr(BESTPATH)){ bestE=E; memcpy(best_a,aa+N,N*sizeof(int)); } else bestE=(long long)1<<62;
  fprintf(stderr,"start E=%lld bestE=%lld mode=%d\n",E,bestE,mode);
  if(mode==1){
    long long starts=0;
    while(now()<deadline){
      for(int i=0;i<N;i++) aa[N+i]=(rnd64()&1)?1:-1;
      computeE(); descend(); record();
      int nwin=(N-w)/stride+1;
      for(int p=0;p<3;p++){
        for(int t=0;t<nwin;t++){ int i0=t*stride; if(i0+w>N) i0=N-w; opt_window(i0,w); record(); }
        descend();
      }
      starts++;
    }
    fprintf(stderr,"starts=%lld bestE=%lld\n",starts,bestE);
    return 0;
  }
  long long passes=0;
  descend();
  while(now()<deadline){
    int nwin=(N-w)/stride+1;
    int order[64]; for(int i=0;i<nwin;i++) order[i]=i;
    for(int i=nwin-1;i>0;i--){ int j=rndint(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    long long before=E;
    for(int t=0;t<nwin;t++){
      int i0=order[t]*stride;
      if(i0+w>N) i0=N-w;
      opt_window(i0,w);
      record();
      if(now()>deadline) break;
    }
    descend();
    passes++;
    if(E>=before){ /* stuck: perturb */
      int q=2+rndint(6);
      for(int t=0;t<q;t++) doflip(rndint(N));
      record();
    }
  }
  fprintf(stderr,"passes=%lld bestE=%lld final E=%lld\n",passes,bestE,E);
  return 0;
}
