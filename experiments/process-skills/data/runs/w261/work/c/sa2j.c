#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 24
static int n=20;
static int L[MAXN][MAXN];
static int BL[MAXN][MAXN];
static int pm[MAXN][MAXN][MAXN];
static int tt[MAXN][MAXN];
static long score;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(xrnd()%(unsigned)m); }
static inline double drand(){ return (double)(xrnd()>>11)*(1.0/9007199254740992.0); }
static void compute_pair(int i,int j){
  const int *a=L[i],*b=L[j]; int *p=pm[i][j];
  for(int c=0;c<n;c++) p[a[c]]=b[c];
  int t=0;
  for(int x=0;x<n;x++){ int y=p[x]; if(y>x&&p[y]==x) t++; }
  tt[i][j]=t;
}
static void full(){ score=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){compute_pair(i,j);score+=tt[i][j];} }
static inline int P(int a,int b){ return a<b?tt[a][b]:tt[b][a]; }
static long oldc(int i,int j){ long s=P(i,j); for(int k=0;k<n;k++){ if(k==i||k==j)continue; s+=P(i,k)+P(j,k);} return s; }
static long contrib(int i,int j){
  long s=0; int a,b;
  for(int k=0;k<n;k++){ if(k==i||k==j) continue;
    a=i<k?i:k;b=i<k?k:i;compute_pair(a,b);s+=tt[a][b];
    a=j<k?j:k;b=j<k?k:j;compute_pair(a,b);s+=tt[a][b]; }
  a=i<j?i:j;b=i<j?j:i;compute_pair(a,b);s+=tt[a][b];
  return s;
}
static int cycId[MAXN]; /* which cycle each symbol belongs to */
static int clen[MAXN];
int main(int argc,char**argv){
  n=atoi(argv[1]); rs=strtoull(argv[2],0,10); long iters=atol(argv[3]);
  double T0=atof(argv[4]),Tend=atof(argv[5]); const char*inp=argv[6]; const char*outp=argv[7];
  double q=argc>8?atof(argv[8]):0.5;
  long swapEvery=argc>9?atol(argv[9]):0;
  FILE*f=fopen(inp,"r"); for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1; fclose(f);
  full(); long best=score; memcpy(BL,L,sizeof L);
  double T=T0; long sinceimp=0;
  for(long it=0;it<iters;it++){
    T=T0*pow(Tend/T0,(double)it/(double)iters);
    if(swapEvery && (it%swapEvery)==0 && it>0){
      /* random view change: transpose or inverse */
      static int tmp[MAXN][MAXN];
      if(ri(2)==0){ for(int i=0;i<n;i++)for(int j=0;j<n;j++) tmp[i][j]=L[j][i]; }
      else { for(int i=0;i<n;i++)for(int j=0;j<n;j++) tmp[i][L[i][j]]=j; }
      memcpy(L,tmp,sizeof(int)*MAXN*MAXN); full();
    }
    int i=ri(n),j=ri(n); if(i==j) continue;
    int a=i<j?i:j,b=i<j?j:i;
    int *p=pm[a][b];
    /* decompose cycles */
    int seen[MAXN]; memset(seen,0,n); int nc=0;
    for(int x=0;x<n;x++) if(!seen[x]){ int y=x; while(!seen[y]){ seen[y]=1; cycId[y]=nc; y=p[y]; } clen[nc]=0; nc++; }
    /* select cycles */
    char sel[MAXN]; int any=0;
    for(int c=0;c<nc;c++){ sel[c]=(drand()<q); if(sel[c]) any=1; }
    if(!any) continue;
    char insel[MAXN];
    for(int x=0;x<n;x++) insel[x]=sel[cycId[x]];
    long old=oldc(i,j);
    char colsel[MAXN];
    for(int c=0;c<n;c++){ colsel[c]=insel[L[i][c]]; if(colsel[c]){ int t2=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t2; } }
    { int bad=0; for(int x=0;x<n;x++){int ss[MAXN]={0};for(int y=0;y<n;y++)ss[L[x][y]]++;for(int z=0;z<n;z++)if(ss[z]!=1)bad=1;} for(int y=0;y<n;y++){int ss[MAXN]={0};for(int x=0;x<n;x++)ss[L[x][y]]++;for(int z=0;z<n;z++)if(ss[z]!=1)bad=1;}
      if(bad){ printf("NOTLATIN at it=%ld i=%d j=%d sel=",it,i,j); for(int c=0;c<nc;c++)printf("%d",sel[c]); printf(" colsel="); for(int c=0;c<n;c++)printf("%d",colsel[c]); printf("\n  pi:"); for(int x=0;x<n;x++)printf(" %d->%d",x,p[x]); printf("\n"); return 6; } }
    long nw=contrib(i,j);
    long d=nw-old;
    int acc=(d>=0)||(drand()<exp((double)d/T));
    if(acc){ score+=d; if(score>best){best=score; memcpy(BL,L,sizeof L);} }
    else { for(int c=0;c<n;c++) if(colsel[c]){ int t2=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t2; } contrib(i,j); }
  }
  printf("best=%ld\n",best);
  FILE*g=fopen(outp,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++) fprintf(g,j?" %d":"%d",BL[i][j]); fprintf(g,"\n");} fclose(g);
  return 0;
}
