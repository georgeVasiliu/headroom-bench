#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 40
static int N;
static unsigned char L[MAXN][MAXN];
static unsigned char pos[MAXN][MAXN];  /* pos[r][s]=c */
static unsigned char ipos[MAXN][MAXN]; /* ipos[c][s]=r */
static int rpc[MAXN][MAXN]; /* intercalates between row pairs */
static int cpc[MAXN][MAXN]; /* intercalates between col pairs */

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndf(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static void setpos(void){
  for(int r=0;r<N;r++) for(int c=0;c<N;c++){ pos[r][L[r][c]]=c; ipos[c][L[r][c]]=r; }
}
/* intercalates between rows r1,r2 : 2-cycles of c->pos[r1][L[r2][c]] */
static int pcrow(int r1,int r2){
  int cnt=0; unsigned char sig[MAXN];
  for(int c=0;c<N;c++) sig[c]=pos[r1][L[r2][c]];
  for(int c=0;c<N;c++) if(sig[c]>c && sig[sig[c]]==c) cnt++;
  return cnt;
}
static int pccol(int c1,int c2){
  int cnt=0; unsigned char sig[MAXN];
  for(int r=0;r<N;r++) sig[r]=ipos[c2][L[r][c1]];
  for(int r=0;r<N;r++) if(sig[r]>r && sig[sig[r]]==r) cnt++;
  return cnt;
}
static long totalrows(void){ long t=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) t+=pcrow(a,b); return t; }
static void printsq(FILE*f){
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ fprintf(f,"%d",L[r][c]); if(c<N-1) fputc(' ',f);} fputc('\n',f);} }

int main(int argc,char**argv){
  N=atoi(argv[1]);
  double secs=atof(argv[2]);
  rs=atoll(argv[3]); if(!rs) rs=88172645463325252ULL;
  const char*init=argc>4?argv[4]:"r";
  if(init[0]=='r'){
    int a[MAXN],b[MAXN]; for(int i=0;i<N;i++){a[i]=i;b[i]=i;}
    for(int i=N-1;i>0;i--){int j=rndn(i+1);int t=a[i];a[i]=a[j];a[j]=t;}
    for(int i=N-1;i>0;i--){int j=rndn(i+1);int t=b[i];b[i]=b[j];b[j]=t;}
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) L[r][c]=(unsigned char)((a[r]+b[c])%N);
  } else {
    FILE*f=fopen(init,"r");
    for(int r=0;r<N;r++) for(int c=0;c<N;c++){int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"bad init\n");return 1;} L[r][c]=v;}
    fclose(f);
  }
  setpos();
  for(int a=0;a<N;a++) for(int b=0;b<N;b++){ rpc[a][b]=pcrow(a,b); cpc[a][b]=pccol(a,b); }
  long cur=totalrows();
  long best=cur;
  char fn[256]; sprintf(fn,"best_%d.txt",N);
  { FILE*f=fopen(fn,"w"); printsq(f); fclose(f);}
  clock_t t0=clock();
  long iters=0;
  double T0=1.5, T1=0.05;
  int cycl[MAXN];
  while(1){
    if((iters&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break; }
    iters++;
    double frac=(double)(clock()-t0)/CLOCKS_PER_SEC/secs; if(frac>1)frac=1;
    double Temp=T0*pow(T1/T0,frac);
    int iscol = (rndn(2)==1);
    int r1=rndn(N), r2; do{r2=rndn(N);}while(r2==r1);
    int sig[MAXN];
    if(!iscol) for(int c=0;c<N;c++) sig[c]=pos[r1][L[r2][c]];
    else       for(int r=0;r<N;r++) sig[r]=ipos[r2][L[r][r1]];
    int start=rndn(N), k=0, x=start;
    do { cycl[k++]=x; x=sig[x]; } while(x!=start && k<N);
    int nS=k;
    if(k<N && (rnd()&1)){
      int y=rndn(N); int in=0; for(int i=0;i<nS;i++) if(cycl[i]==y) in=1;
      if(!in){ int m=0, z=y; do{ cycl[nS+m++]=z; z=sig[z]; }while(z!=y && nS+m<N); nS+=m; }
    }
    int (*P)[MAXN] = iscol?cpc:rpc;
    long before=0;
    for(int r=0;r<N;r++) if(r!=r1) before+=P[r1][r];
    for(int r=0;r<N;r++) if(r!=r2 && r!=r1) before+=P[r2][r];
    if(!iscol){ for(int i=0;i<nS;i++){int c=cycl[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;} }
    else      { for(int i=0;i<nS;i++){int c=cycl[i]; unsigned char t=L[c][r1]; L[c][r1]=L[c][r2]; L[c][r2]=t;} }
    setpos();
    long after=0;
    for(int r=0;r<N;r++) if(r!=r1) after+=P[r1][r]=P[r][r1]=(iscol?pccol(r1,r):pcrow(r1,r));
    for(int r=0;r<N;r++) if(r!=r2 && r!=r1) after+=P[r2][r]=P[r][r2]=(iscol?pccol(r2,r):pcrow(r2,r));
    long d=after-before;
    int ok = (d>=0) || (rndf() < exp(d/Temp));
    if(ok){
      cur+=d;
      if(cur>best){best=cur; FILE*f=fopen(fn,"w"); printsq(f); fclose(f);}
    } else {
      if(!iscol){ for(int i=0;i<nS;i++){int c=cycl[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;} }
      else      { for(int i=0;i<nS;i++){int c=cycl[i]; unsigned char t=L[c][r1]; L[c][r1]=L[c][r2]; L[c][r2]=t;} }
      setpos();
      for(int r=0;r<N;r++) if(r!=r1) P[r1][r]=P[r][r1]=(iscol?pccol(r1,r):pcrow(r1,r));
      for(int r=0;r<N;r++) if(r!=r2 && r!=r1) P[r2][r]=P[r][r2]=(iscol?pccol(r2,r):pcrow(r2,r));
    }
  }
  printf("N=%d best=%ld cur=%ld total=%ld iters=%ld\n",N,best,cur,totalrows(),iters);
  return 0;
}
