#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 40
static int n;
static int L[MAXN][MAXN], inv[MAXN][MAXN], pos[MAXN][MAXN];
static int T[MAXN][MAXN];
static long long total;
static unsigned long long rngstate;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(){ return (double)(rnd()>>11)/9007199254740992.0; }
static inline int pairt(int r1,int r2){ int c=0; for(int s=0;s<n;s++){ int t2=L[r2][inv[r1][s]]; if(t2>s && L[r2][inv[r1][t2]]==s) c++; } return c; }
static void fullT(){ total=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){ int v=pairt(r1,r2); T[r1][r2]=v; total+=v; } }
static void buildinv(){
  for(int r=0;r<n;r++)for(int s=0;s<n;s++) inv[r][s]=-1;
  for(int s=0;s<n;s++)for(int c=0;c<n;c++) pos[s][c]=-1;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){ inv[r][L[r][c]]=c; pos[L[r][c]][c]=r; }
}
static inline void setcell(int r,int c,int v){ L[r][c]=v; inv[r][v]=c; pos[v][c]=r; }
static int inrow[MAXN];
static long long sumAffected(int*rows,int k){
  for(int i=0;i<n;i++) inrow[i]=0;
  for(int i=0;i<k;i++) inrow[rows[i]]=1;
  long long s=0;
  for(int i=0;i<k;i++){ int r=rows[i];
    for(int r2=0;r2<n;r2++){ if(r2==r) continue; if(inrow[r2] && r2<r) continue; int lo=r<r2?r:r2, hi=r<r2?r2:r; s+=T[lo][hi]; } }
  return s;
}
static void updateAffected(int*rows,int k){
  for(int i=0;i<k;i++){ int r=rows[i];
    for(int r2=0;r2<n;r2++){ if(r2==r) continue; int lo=r<r2?r:r2, hi=r<r2?r2:r; T[lo][hi]=pairt(lo,hi); } }
}
static int allcyc[MAXN][MAXN], cylen[MAXN], rows[MAXN], visited[MAXN];
static int findcycles(int a,int b){ // returns number of cycles with len>=3, fills allcyc
  memset(visited,0,sizeof(int)*n); int ncyc=0;
  for(int start=0;start<n;start++){ if(visited[start]) continue; int len=0,r=start;
    do{ visited[r]=1; allcyc[ncyc][len++]=r; r=pos[b][inv[r][a]]; }while(r!=start&&len<n);
    cylen[ncyc++]=len; }
  return ncyc;
}
static void doswitch(int*a_,int k,int a,int b){
  for(int i=0;i<k;i++){ int r=a_[i]; int ca=inv[r][a], cb=inv[r][b]; setcell(r,ca,b); setcell(r,cb,a); }
}
int main(int argc,char**argv){
  int iters=atoi(argv[1]); double T0=atof(argv[2]), T1=atof(argv[3]); int seed=atoi(argv[4]);
  const char* startf = argc>5?argv[5]:NULL; const char* outf = argc>6?argv[6]:"best.txt";
  n = argc>7?atoi(argv[7]):20;
  rngstate = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+12345);
  for(int i=0;i<10;i++) rnd();
  if(startf && strcmp(startf,"none")){ FILE*f=fopen(startf,"r"); if(fscanf(f,"%d",&n)!=1) return 1; for(int r=0;r<n;r++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1) return 1; fclose(f);}
  else { for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r+c)%n; }
  buildinv();
  if(!(startf&&strcmp(startf,"none"))){ // randomize with random switches
    for(int t=0;t<200*n;t++){ int a=rndi(n),b=rndi(n); if(a==b) continue; int nc=findcycles(a,b);
      int cnt=0; for(int i=0;i<nc;i++) if(cylen[i]>=3) cnt++; if(!cnt) continue;
      int which=rndi(cnt),pick=-1; for(int i=0;i<nc;i++){ if(cylen[i]>=3){ if(which==0){pick=i;break;} which--; } }
      doswitch(allcyc[pick],cylen[pick],a,b); }
    buildinv();
  }
  fullT();
  long long best=total; long long nmov=0,nacc=0; static int bestL[MAXN][MAXN]; memcpy(bestL,L,sizeof(L));
  for(int it=0; it<iters; it++){
    double temp = T0*pow(T1/T0,(double)it/(double)iters);
    int a=rndi(n), b=rndi(n); if(a==b) continue;
    int nc=findcycles(a,b);
    int cnt=0; for(int i=0;i<nc;i++) if(cylen[i]>=3) cnt++;
    if(cnt==0) continue;
    int which=rndi(cnt),pick=-1; for(int i=0;i<nc;i++){ if(cylen[i]>=3){ if(which==0){pick=i;break;} which--; } }
    nmov++; int k=cylen[pick]; memcpy(rows,allcyc[pick],sizeof(int)*k);
    long long olds=sumAffected(rows,k);
    doswitch(rows,k,a,b);
    updateAffected(rows,k);
    long long news=sumAffected(rows,k);
    long long delta=news-olds;
    if(it%1000==0){ long long rc=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++) rc+=T[r1][r2];
       if(rc!=total+delta){ printf("TSUM MISMATCH it=%d total=%lld delta=%lld sumT=%lld\n",it,total,delta,rc); return 0;} }
    if(delta>=0 || rndd() < exp((double)delta/temp)){
      total+=delta; nacc++;
      if(total>best){ best=total; memcpy(bestL,L,sizeof(L)); }
    } else {
      doswitch(rows,k,a,b); updateAffected(rows,k);
    }
  }
  FILE*f=fopen(outf,"w"); fprintf(f,"%d\n",n); for(int r=0;r<n;r++){ for(int c=0;c<n;c++) fprintf(f,"%d ",bestL[r][c]); fprintf(f,"\n"); } fclose(f);
  printf("best=%lld moves=%lld acc=%lld\n",best,nmov,nacc);
  return 0;
}
