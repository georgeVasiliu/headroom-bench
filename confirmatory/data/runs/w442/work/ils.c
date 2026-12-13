#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 40
static int N;
static unsigned char L[MAXN][MAXN];
static unsigned char pos[MAXN][MAXN];
static unsigned char ipos[MAXN][MAXN];
static int rpc[MAXN][MAXN];
static unsigned char BL[MAXN][MAXN];
static int cpc[MAXN][MAXN];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndf(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static void setpos(void){
  for(int r=0;r<N;r++) for(int c=0;c<N;c++){ pos[r][L[r][c]]=c; ipos[c][L[r][c]]=r; }
}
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

static void applyswap(int r1,int r2,int iscol,int *cyc,int nS){
  if(!iscol){ for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;} }
  else      { for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[c][r1]; L[c][r1]=L[c][r2]; L[c][r2]=t;} }
  setpos();
}
static int PA[MAXN*MAXN],PB[MAXN*MAXN],NP;
static void collectpairs(int r1,int r2,int iscol,int *cyc,int nS){
  NP=0;
  if(!iscol){
    for(int x=0;x<N;x++) if(x!=r1){ int a=x<r1?x:r1,b=x<r1?r1:x; PA[NP]=a;PB[NP++]=b; }
    for(int x=0;x<N;x++) if(x!=r2&&x!=r1){ int a=x<r2?x:r2,b=x<r2?r2:x; PA[NP]=a;PB[NP++]=b; }
  } else {
    unsigned char in[MAXN]; for(int x=0;x<N;x++) in[x]=0;
    for(int i=0;i<nS;i++) in[cyc[i]]=1;
    for(int a=0;a<N;a++) if(in[a]) for(int b=0;b<N;b++) if(b!=a){ int u=a<b?a:b,v=a<b?b:a; int dup=0; for(int q=0;q<NP;q++) if(PA[q]==u&&PB[q]==v){dup=1;break;} if(!dup){PA[NP]=u;PB[NP++]=v;} }
  }
}
static long trymove(int r1,int r2,int iscol,int *cyc,int nS){
  collectpairs(r1,r2,iscol,cyc,nS);
  long before=0; for(int i=0;i<NP;i++) before+=rpc[PA[i]][PB[i]];
  if(!iscol){ for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;} }
  else      { for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[c][r1]; L[c][r1]=L[c][r2]; L[c][r2]=t;} }
  setpos();
  long after=0; for(int i=0;i<NP;i++){ int a=PA[i],b=PB[i]; rpc[a][b]=rpc[b][a]=pcrow(a,b); after+=rpc[a][b]; }
  return after-before;
}
static void revertswap(int r1,int r2,int iscol,int *cyc,int nS){
  if(!iscol){ for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;} }
  else      { for(int i=0;i<nS;i++){int c=cyc[i]; unsigned char t=L[c][r1]; L[c][r1]=L[c][r2]; L[c][r2]=t;} }
  setpos();
  for(int i=0;i<NP;i++){ int a=PA[i],b=PB[i]; rpc[a][b]=rpc[b][a]=pcrow(a,b); }
}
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
  for(int a=0;a<N;a++) for(int b=0;b<N;b++){ rpc[a][b]=pcrow(a,b); }
  long cur=totalrows(), best=cur;
  char fn[256]; sprintf(fn,"best_%d.txt",N);
  { memcpy(BL,L,sizeof(L)); FILE*f=fopen(fn,"w"); printsq(f); fclose(f);}
  clock_t t0=clock();
  long iters=0, lastimp=0;
  double Temp=0.2;
  int cyc[MAXN], sig[MAXN], oncyc[MAXN];
  while(1){
    if((iters&127)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break; }
    iters++;
    int iscol=rndn(2);
    int r1=rndn(N), r2; do{r2=rndn(N);}while(r2==r1);
    if(!iscol) for(int c=0;c<N;c++) sig[c]=pos[r1][L[r2][c]];
    else       for(int r=0;r<N;r++) sig[r]=ipos[r2][L[r][r1]];
    for(int c=0;c<N;c++) oncyc[c]=0;
    int nS=0, first=rndn(N);
    /* mark chosen cycles: always the one containing first; others with prob 1/3 */
    for(int c=0;c<N;c++) if(sig[c]!=c && !oncyc[c]){
      int isfirst=0, x=c;
      do{ if(x==first) isfirst=1; x=sig[x]; }while(x!=c);
      if(isfirst || rndn(3)==0){
        x=c; do{ oncyc[x]=1; cyc[nS++]=x; x=sig[x]; }while(x!=c);
      }
    }
    long d=trymove(r1,r2,iscol,cyc,nS);
    int ok = (d>0) || (d==0? (rndn(2)==0) : (rndf()<exp(d/Temp)));
    if(ok){
      cur+=d;
      if(cur>best){
        best=cur; lastimp=iters; Temp=0.2;
        memcpy(BL,L,sizeof(L)); FILE*f=fopen(fn,"w"); printsq(f); fclose(f);
      }
    } else {
      revertswap(r1,r2,iscol,cyc,nS);
    }
    if(iters-lastimp>60000){ /* perturb from best */
      lastimp=iters;
      memcpy(L,BL,sizeof(L)); setpos(); for(int a=0;a<N;a++) for(int b=0;b<N;b++) rpc[a][b]=pcrow(a,b); cur=best;
      for(int k=0;k<6;k++){
        int ic=rndn(2); int a=rndn(N),b; do{b=rndn(N);}while(b==a);
        if(!ic) for(int c=0;c<N;c++) sig[c]=pos[a][L[b][c]];
        else    for(int r=0;r<N;r++) sig[r]=ipos[b][L[r][a]];
        int m=0,st=rndn(N),x=st; do{cyc[m++]=x;x=sig[x];}while(x!=st&&m<N);
        cur+=trymove(a,b,ic,cyc,m);
      }
    }
    if((iters&65535)==0){ Temp*=1.0; }
  }
  printf("N=%d best=%ld cur=%ld total=%ld iters=%ld\n",N,best,cur,totalrows(),iters);
  return 0;
}
