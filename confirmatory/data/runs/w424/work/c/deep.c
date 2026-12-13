#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT]; static int c[N]; static int E;
static uint64_t rs; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(uint64_t)n);}
static void computeE(void){E=0;const int8_t*x=b+PAD;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=x[i]*x[i+k];c[k]=s;E+=s*s;}}
static inline int deltaE(int i){int ai=b[PAD+i];int d=0;const int8_t*p=b+PAD+i;for(int k=1;k<N;k++){int dk=-2*ai*(p[k]+p[-k]);d+=dk*((c[k]<<1)+dk);}return d;}
static inline void applyFlip(int i){int ai=b[PAD+i];const int8_t*p=b+PAD+i;for(int k=1;k<N;k++)c[k]+=-2*ai*(p[k]+p[-k]);b[PAD+i]=-ai;}
static int D[N]; static short V[N][N]; static int G[N][N];
static void rebuild(void){
  const int8_t*x=b+PAD;
  for(int i=0;i<N;i++) D[i]=deltaE(i);
  int pre[N+2];
  for(int m=0;m<=2*N-2;m++){
    int tlo=m-(N-1); if(tlo<0)tlo=0; int thi=m; if(thi>N-1)thi=N-1;
    pre[0]=0; for(int t=tlo;t<=thi;t++) pre[t-tlo+1]=pre[t-tlo]+x[t]*x[m-t];
    for(int i=0;i<=m/2 && i<N;i++){ int j=m-i; if(j>=N||j<=i) continue;
      int lo=0; if(m-N+1>lo) lo=m-N+1;
      int hi=N-1; if(m<hi) hi=m;
      V[i][j]=(lo>hi)?0:(short)(pre[hi-tlo+1]-pre[lo-tlo]);
    }
  }
  for(int i=0;i<N;i++){ int ai=x[i];
    for(int j=i+1;j<N;j++){ int d=j-i; int aj=x[j];
      int dki=-2*ai*(aj + (2*i-j>=0?x[2*i-j]:0));
      int dkj=-2*aj*((2*j-i<N?x[2*j-i]:0) + ai);
      G[i][j]=8*ai*aj*(2*c[d]+V[i][j]+dki+dkj);
    }
  }
}
static int bestA[N]; static int bestE=INT_MAX;
static void saveBest(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fprintf(f,"%d\n",bestE);fclose(f);}
/* returns 1 if applied an improving move (1,2,3 flips) */
static int descendStep(int maxk){
  rebuild();
  int bd=0,bi=-1,bj=-1,bk=-1;
  for(int i=0;i<N;i++) if(D[i]<bd){bd=D[i];bi=i;bj=-1;}
  if(maxk>=2){
    for(int i=0;i<N;i++){ int di=D[i]; const int*Gi=G[i];
      for(int j=i+1;j<N;j++){ int t=di+D[j]+Gi[j]; if(t<bd){bd=t;bi=i;bj=j;bk=-1;} } }
  }
  if(maxk>=3){
    for(int i=0;i<N;i++){ const int*Gi=G[i]; int di=D[i];
      for(int j=i+1;j<N;j++){ int p=di+D[j]+Gi[j]; const int*Gj=G[j];
        for(int l=j+1;l<N;l++){ int t=p+D[l]+Gi[l]+Gj[l]; if(t<bd){bd=t;bi=i;bj=j;bk=l;} } } }
  }
  if(bi<0) return 0;
  int d1=deltaE(bi); applyFlip(bi); E+=d1;
  if(bj>=0){ int d2=deltaE(bj); applyFlip(bj); E+=d2; }
  if(bk>=0){ int d3=deltaE(bk); applyFlip(bk); E+=d3; }
  return 1;
}
static int fullDescent(int maxk){ int cnt=0; while(descendStep(maxk)) cnt++; return cnt; }
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1; rs=rs*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  long budget=argc>2?atol(argv[2]):1000;   /* number of ILS iterations */
  int maxk=argc>3?atoi(argv[3]):3;
  int kickmin=argc>4?atoi(argv[4]):3;
  int kickmax=argc>5?atoi(argv[5]):12;
  const char*start=argc>6?argv[6]:"";
  memset(b,0,TOT); int8_t*x=b+PAD; int haveBest=0;
  if(start[0]){FILE*f=fopen(start,"r");if(f){int i=0,ch;while((ch=fgetc(f))!=EOF&&i<N){if(ch=='+'||ch=='-')x[i++]=ch=='+'?1:-1;}fclose(f);if(i==N){computeE();bestE=E;for(int k=0;k<N;k++)bestA[k]=x[k];haveBest=1;fprintf(stderr,"start E=%d\n",E);}}}
  int run=0;
  while(run<budget){
    run++;
    if(run==1&&!haveBest){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; computeE(); }
    else if(run>1){ for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=kickmin+rndn(kickmax-kickmin+1); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; computeE(); }
    fullDescent(maxk);
    if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bestA[k]=x[k]; saveBest("/work/best.txt"); fprintf(stderr,"E=%d run=%d\n",E,run); }
  }
  printf("BEST %d\n",bestE); return 0;
}
