#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT]; static int c[N]; static int E;
static int tabuP[N]; static long iter=0;
static uint64_t rs; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(uint64_t)n);}
static void computeE(void){E=0;const int8_t*x=b+PAD;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=x[i]*x[i+k];c[k]=s;E+=s*s;}}
static inline int deltaE(int i){int ai=b[PAD+i];int d=0;const int8_t*p=b+PAD+i;for(int k=1;k<N;k++){int dk=-2*ai*(p[k]+p[-k]);d+=dk*((c[k]<<1)+dk);}return d;}
static inline void applyFlip(int i){int ai=b[PAD+i];const int8_t*p=b+PAD+i;for(int k=1;k<N;k++)c[k]+=-2*ai*(p[k]+p[-k]);b[PAD+i]=-ai;}
static int D[N]; static short U[N][N]; static short V[N][N];
static void buildTables(void){
  const int8_t*x=b+PAD;
  for(int i=0;i<N;i++) D[i]=deltaE(i);
  for(int d=1;d<N;d++){ int acc=0; for(int j=N-1;j>=d;j--){ acc+= x[j-d]*x[j]; U[j-d][j]=(short)acc; } }
  int pre[N+2];
  for(int m=0;m<=2*N-2;m++){
    int tlo=m-(N-1); if(tlo<0)tlo=0; int thi=m; if(thi>N-1)thi=N-1;
    pre[0]=0; for(int t=tlo;t<=thi;t++) pre[t-tlo+1]=pre[t-tlo]+x[t]*x[m-t];
    for(int i=0;i<=m/2 && i<N;i++){ int j=m-i; if(j>=N||j<=i) continue;
      int lo=0; if(m-N+1>lo) lo=m-N+1;
      int hi=N-1; if(m<hi) hi=m;
      if(lo>hi){ V[i][j]=0; continue; }
      V[i][j]=(short)(pre[hi-tlo+1]-pre[lo-tlo]);
    }
  }
}
static int bestA[N]; static int bestE=INT_MAX;
static void saveBest(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fprintf(f,"%d\n",bestE);fclose(f);}
static int verify=0;
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1; rs=rs*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  long budget=argc>2?atol(argv[2]):100000;
  int tmin=argc>3?atoi(argv[3]):4;
  int tmax=argc>4?atoi(argv[4]):12;
  int chunk=argc>5?atoi(argv[5]):100000;
  const char*start=argc>6?argv[6]:"";
  verify=argc>7?atoi(argv[7]):0;
  memset(b,0,TOT); int8_t*x=b+PAD; int haveBest=0;
  if(start[0]){FILE*f=fopen(start,"r");if(f){int i=0,ch;while((ch=fgetc(f))!=EOF&&i<N){if(ch=='+'||ch=='-')x[i++]=ch=='+'?1:-1;}fclose(f);if(i==N){computeE();bestE=E;for(int k=0;k<N;k++)bestA[k]=x[k];haveBest=1;}}}
  if(verify){
    for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
    computeE(); buildTables();
    for(int t=0;t<300;t++){ int i=rndn(N), j=rndn(N); if(i==j)continue; if(i>j){int q=i;i=j;j=q;}
      int k0=j-i; int ai=x[i], aj=x[j];
      int dki=-2*ai*(aj + (2*i-j>=0?x[2*i-j]:0));
      int dkj=-2*aj*((2*j-i<N?x[2*j-i]:0) + ai);
      long form=(long)D[i]+D[j]+8*(long)ai*aj*((long)c[k0]+V[i][j]+c[k0]+dki+dkj);
      int d1=deltaE(i); applyFlip(i); int d2=deltaE(j); applyFlip(j); int bf=d1+d2; applyFlip(j); applyFlip(i);
      if(bf!=form){printf("MISMATCH %d %d form=%ld bf=%d\n",i,j,form,bf);return 1;}
    }
    printf("verify OK\n");return 0;
  }
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(run==1&&!haveBest){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else if(run>1){ for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=4+rndn(12); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
    computeE(); memset(tabuP,0,sizeof(tabuP));
    long lim=budget-total; if(lim>chunk) lim=chunk;
    for(long t=0;t<lim;t++){
      iter++;
      buildTables();
      int bd=INT_MAX,bi=-1,bj=-1;
      for(int i=0;i<N;i++){
        int ai=x[i];
        if(tabuP[i]<=iter && D[i]<bd){ bd=D[i]; bi=i; bj=-1; }
        int ti=tabuP[i];
        for(int j=i+1;j<N;j++){
          if(ti>iter||tabuP[j]>iter) continue;
          int aj=x[j]; int k0=j-i;
          int dki=-2*ai*(aj + (2*i-j>=0?x[2*i-j]:0));
          int dkj=-2*aj*((2*j-i<N?x[2*j-i]:0) + ai);
          int dd=D[i]+D[j]+8*ai*aj*(2*c[k0]+V[i][j]+dki+dkj);
          if(dd<bd){ bd=dd; bi=i; bj=j; }
        }
      }
      if(bi<0){ memset(tabuP,0,sizeof(tabuP)); continue; }
      int d1=deltaE(bi); applyFlip(bi); E+=d1; tabuP[bi]=iter+tmin+rndn(tmax-tmin+1);
      if(bj>=0){ int d2=deltaE(bj); applyFlip(bj); E+=d2; tabuP[bj]=iter+tmin+rndn(tmax-tmin+1); }
      if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bestA[k]=x[k]; saveBest("/work/best.txt"); fprintf(stderr,"E=%d it=%ld run=%d\n",E,iter,run); }
    }
    total+=lim;
  }
  printf("BEST %d\n",bestE); return 0;
}
