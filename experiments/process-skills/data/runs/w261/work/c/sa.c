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
static long oldc(int i,int j){
  long s=P(i,j);
  for(int k=0;k<n;k++){ if(k==i||k==j)continue; s+=P(i,k)+P(j,k);} return s;
}
static long contrib(int i,int j){
  long s=0; int a,b;
  for(int k=0;k<n;k++){ if(k==i||k==j) continue;
    a=i<k?i:k;b=i<k?k:i;compute_pair(a,b);s+=tt[a][b];
    a=j<k?j:k;b=j<k?k:j;compute_pair(a,b);s+=tt[a][b]; }
  a=i<j?i:j;b=i<j?j:i;compute_pair(a,b);s+=tt[a][b];
  return s;
}
static int cyc[MAXN][MAXN],clen[MAXN],nc;
static int sig[MAXN],tmp1[MAXN],tmp2[MAXN],sav1[MAXN],sav2[MAXN];
static void decompose(int i,int j){
  int *p=pm[i<j?i:j][i<j?j:i]; char seen[MAXN]; memset(seen,0,n); nc=0;
  for(int x=0;x<n;x++) if(!seen[x]){ int y=x,k=0; while(!seen[y]){ seen[y]=1; cyc[nc][k++]=y; y=p[y]; } clen[nc]=k; nc++; }
}
int main(int argc,char**argv){
  n=atoi(argv[1]); rs=strtoull(argv[2],0,10); long iters=atol(argv[3]);
  double T0=atof(argv[4]),Tend=atof(argv[5]); const char*inp=argv[6]; const char*outp=argv[7];
  FILE*f=fopen(inp,"r"); for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1; fclose(f);
  full(); long best=score; memcpy(BL,L,sizeof L);
  double T=T0;
  for(long it=0;it<iters;it++){
    T=T0*pow(Tend/T0,(double)it/(double)iters);
    int i=ri(n),j=ri(n); if(i==j) continue;
    decompose(i,j);
    /* choose subset of cycles */
    int any=0;
    for(int x=0;x<n;x++) sig[x]=x;
    double q=(xrnd()&1)?0.5:0.5;
    for(int c=0;c<nc;c++){
      if(clen[c]<2) continue;
      if(drand()<q){ any=1; for(int k=0;k<clen[c];k++) sig[cyc[c][k]]=cyc[c][(k+1)%clen[c]]; }
    }
    if(!any) continue;
    for(int c=0;c<n;c++){ sav1[c]=L[i][c]; sav2[c]=L[j][c]; }
    for(int c=0;c<n;c++){ tmp1[c]=sig[L[i][c]]; tmp2[c]=sig[L[j][c]]; }
    long old=oldc(i,j);
    for(int c=0;c<n;c++){ L[i][c]=tmp1[c]; L[j][c]=tmp2[c]; }
    long nw=contrib(i,j);
    long d=nw-old;
    int acc = (d>=0) || (drand()<exp((double)d/T));
    if(acc){ score+=d; if(score>best){ best=score; memcpy(BL,L,sizeof L); } }
    else { for(int c=0;c<n;c++){ L[i][c]=sav1[c]; L[j][c]=sav2[c]; } contrib(i,j); }
  }
  printf("best=%ld score=%ld\n",best,score);
  FILE*g=fopen(outp,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++) fprintf(g,j?" %d":"%d",BL[i][j]); fprintf(g,"\n");} fclose(g);
  return 0;
}
