#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 32
static int N;
static int L[MAXN][MAXN];
static int tau[MAXN][MAXN][MAXN];
static int cnt[MAXN][MAXN];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static int recompute(int r,int s){
  if(r>s){int t=r;r=s;s=t;}
  int pos[MAXN];
  for(int c=0;c<N;c++) pos[L[s][c]]=c;
  for(int c=0;c<N;c++) tau[r][s][c]=pos[L[r][c]];
  int c2=0;
  for(int c=0;c<N;c++){int t=tau[r][s][c]; if(t>c&&tau[r][s][t]==c) c2++;}
  int d=c2-cnt[r][s]; cnt[r][s]=c2; return d;
}
static long long fullinit(){
  long long sc=0;
  for(int r=0;r<N;r++)for(int s=0;s<N;s++)cnt[r][s]=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++) sc+=recompute(r,s);
  return sc;
}
static int islatin(){
  for(int r=0;r<N;r++){int m[MAXN]={0};for(int c=0;c<N;c++){if(L[r][c]<0||L[r][c]>=N)return 0;if(m[L[r][c]]++)return 0;}}
  for(int c=0;c<N;c++){int m[MAXN]={0};for(int r=0;r<N;r++)if(m[L[r][c]]++)return 0;}
  return 1;
}
static void writeL(const char*fn){
  FILE*f=fopen(fn,"w"); for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");} fclose(f);
}
static int readL(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return 0;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
static void dihedral(){
  int m=N/2; int idx[2][MAXN];
  for(int e=0;e<2;e++)for(int i=0;i<m;i++)idx[e][i]=e*m+i;
  for(int e=0;e<2;e++)for(int i=0;i<m;i++)for(int f2=0;f2<2;f2++)for(int j=0;j<m;j++){
    int ni=((i+(e==0?j:-j))%m+m)%m, ne=(e+f2)%2;
    L[idx[e][i]][idx[f2][j]]=idx[ne][ni];
  }
}
// random latin square via row-by-row perfect matching (Kuhn)
static int matchR[MAXN];
static int g[MAXN][MAXN];
static int vis[MAXN];
static int tryk(int c){
  for(int s=0;s<N;s++) if(g[c][s]&&!vis[s]){ vis[s]=1; if(matchR[s]<0||tryk(matchR[s])){matchR[s]=c;return 1;} }
  return 0;
}
static void randomLatin(){
  int used[MAXN][MAXN]; memset(used,0,sizeof used);
  for(int r=0;r<N;r++){
    for(int c=0;c<N;c++)for(int s=0;s<N;s++) g[c][s]=!used[c][s];
    for(int s=0;s<N;s++)matchR[s]=-1;
    for(int c=0;c<N;c++){memset(vis,0,sizeof vis);tryk(c);}
    for(int s=0;s<N;s++){ L[r][matchR[s]]=s; used[matchR[s]][s]=1; }
  }
}
int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):20;
  const char*outf=argc>2?argv[2]:"best.txt";
  long long iters=argc>3?atoll(argv[3]):20000000;
  int starttype=argc>4?atoi(argv[4]):0; //0 dihedral,1 random,2 file(outf)
  if(starttype==0)dihedral(); else if(starttype==1)randomLatin(); else if(!readL(outf)){dihedral();}
  if(!islatin()){printf("bad start\n");return 1;}
  long long cur=fullinit();
  long long best=cur;
  // only write if better than existing file
  long long filebest=-1;
  { FILE*f=fopen(outf,"r"); if(f){fclose(f); long long tmp; /*assume file is a square; compute*/ 
      int save[MAXN][MAXN]; memcpy(save,L,sizeof L);
      if(readL(outf)&&islatin()){filebest=0; for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int pos[MAXN];for(int c=0;c<N;c++)pos[L[s][c]]=c;for(int c=0;c<N;c++){int t=pos[L[r][c]];if(t>c&&pos[L[r][t]]==c)filebest++;}}}
      memcpy(L,save,sizeof L); } }
  printf("start %lld filebest %lld\n",cur,filebest);
  if(cur>filebest) writeL(outf);
  double T0=argc>5?atof(argv[5]):3.0; double T=T0;
  for(long long it=0; it<iters; it++){
    if((it&0x3FFFF)==0){ double frac=(double)it/iters; T=T0*(1.0-frac)+0.02; }
    int r=rndi(N), s=rndi(N); if(r==s) continue;
    if(r>s){int t=r;r=s;s=t;}
    // collect cycles
    int c=rndi(N);
    // walk cycle from c
    int cyc[MAXN], nc=0, x=c;
    do{ cyc[nc++]=x; x=tau[r][s][x]; }while(x!=c);
    if(nc==N) continue; // full cycle: skip (would make rows equal)
    // bias: prefer short cycles sometimes
    int picklen;
    // choose cycle containing c; already have it
    // do swap of rows r,s on columns in cyc
    for(int i=0;i<nc;i++){int cc=cyc[i]; int tmp=L[r][cc]; L[r][cc]=L[s][cc]; L[s][cc]=tmp;}
    long long delta=recompute(r,s);
    for(int r3=0;r3<N;r3++){ if(r3==r||r3==s) continue; delta+=recompute(r,r3); delta+=recompute(s,r3);}
    if(delta>=0 || (rnd()%1000000) < (unsigned long long)(1000000.0*exp((double)delta/T))){
      cur+=delta;
      if(cur>best){best=cur; if(cur>filebest) writeL(outf);}
    } else {
      for(int i=0;i<nc;i++){int cc=cyc[i]; int tmp=L[r][cc]; L[r][cc]=L[s][cc]; L[s][cc]=tmp;}
      recompute(r,s);
      for(int r3=0;r3<N;r3++){ if(r3==r||r3==s) continue; recompute(r,r3); recompute(s,r3);}
    }
  }
  printf("best %lld\n",best);
  return 0;
}
