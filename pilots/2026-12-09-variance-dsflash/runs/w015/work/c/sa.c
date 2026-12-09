#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 24
int n;
int L[MAXN][MAXN], rpos[MAXN][MAXN], cpos[MAXN][MAXN];
/* intercalate count via row pairs */
int countRowPair(int r1,int r2){
  int sig[MAXN];
  for(int c=0;c<n;c++) sig[L[r1][c]]=L[r2][c];
  int k=0;
  for(int x=0;x<n;x++){ int y=sig[x]; if(y!=x && sig[y]==x) k++; }
  return k/2;
}
int totalCount(){
  int t=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) t+=countRowPair(a,b);
  return t;
}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int k){ return (int)(xr()%(unsigned long long)k);}
int cells[MAXN*MAXN+4][2];
int ncells;
/* perform one move: returns 0 if no-op */
int doMove(int r,int c,int s2){
  int s1=L[r][c];
  ncells=0;
  int cr=r, cc=c;
  for(;;){
    cells[ncells][0]=cr; cells[ncells][1]=cc; ncells++; /* cell with s1 */
    int c2=rpos[cr][s2];
    cells[ncells][0]=cr; cells[ncells][1]=c2; ncells++; /* cell with s2 */
    int r2=cpos[c2][s1];
    if(r2==r && c2==c) break;
    cr=r2; cc=c2;
    if(ncells>n*n) return 0;
  }
  /* swap s1<->s2 in all cells */
  for(int i=0;i<ncells;i++){
    int rr=cells[i][0], cx=cells[i][1];
    int sv = (L[rr][cx]==s1)?s2:s1;
    L[rr][cx]=sv;
    rpos[rr][sv]=cx; cpos[cx][sv]=rr;
  }
  return 1;
}
void printSq(){
  for(int r=0;r<n;r++){for(int c=0;c<n;c++) printf(c?" %d":"%d",L[r][c]); printf("\n");}
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  int seedmode=atoi(argv[2]); /* 0: cyclic, 1: Z2^2xZ5 / etc */
  if(seedmode==0){ for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r+c)%n; }
  else if(seedmode==1){
    /* group Z2 x Z(n/2) : L[(a,i)][(b,j)] = (a^b, i+j) with rows (a,i) */
    int m=n/2;
    for(int r=0;r<n;r++){ int a=r/m,i=r%m; for(int c=0;c<n;c++){int b=c/m,j=c%m; L[r][c]=(a^b)*m + ((i+j)%m);} }
  }
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){ rpos[r][L[r][c]]=c; cpos[c][L[r][c]]=r; }
  int cur=totalCount();
  printf("seed %d total %d\n",seedmode,cur); fflush(stdout);
  if(argc>3) return 0;
  int best=cur;
  double T0=atof(argv[4]), T1=atof(argv[5]);
  long iters=atol(argv[6]);
  /* SA */
  double T=T0;
  for(long it=0;it<iters;it++){
    if((it&0xFFFF)==0){ T=T0*pow(T1/T0,(double)it/iters); }
    int r=rnd(n), c=rnd(n), s2=rnd(n);
    if(s2==L[r][c]) continue;
    /* save affected pairs */
    int pr[MAXN]; int np=0;
    /* do move */
    /* snapshot paircounts for rows involved */
    static int saved[MAXN][MAXN];
    int rowsIn[MAXN]; int nr=0;
    /* we must know rows before move: get cycle first */
    /* easier: save all pair counts for affected rows after determining rows */
    /* We'll just recompute delta using row-pair counts limited to affected rows */
    /* First find rows of cycle without modifying: replicate walk */
    {
      int s1=L[r][c]; int cr=r,cc=c,k=0;
      while(1){ rowsIn[nr++]=cr; int c2=rpos[cr][s2]; int r2=cpos[c2][s1]; if(r2==r&&c2==c) break; cr=r2;cc=c2; if(++k>n*n) break;}
    }
    /* dedupe rowsIn */
    int ur[MAXN]; int nu=0;
    for(int i=0;i<nr;i++){int f=0;for(int j=0;j<nu;j++) if(ur[j]==rowsIn[i]){f=1;break;} if(!f) ur[nu++]=rowsIn[i];}
    for(int i=0;i<nu;i++) for(int j=0;j<n;j++) saved[i][j]=countRowPair(ur[i],j);
    doMove(r,c,s2);
    int nv=0;
    for(int i=0;i<nu;i++) for(int j=0;j<n;j++){ if(ur[i]<j) nv+=countRowPair(ur[i],j); else if(ur[i]>j) nv+=countRowPair(j,ur[i]); }
    /* old value */
    int ov=0;
    for(int i=0;i<nu;i++) for(int j=0;j<n;j++){ if(ur[i]<j) ov+=saved[i][j]; else if(ur[i]>j) ov+=saved[j][0+0]; }
    /* careful: saved only indexed by i for row ur[i]; need symmetric access */
    /* recompute ov properly */
    ov=0;
    for(int i=0;i<nu;i++) for(int j=0;j<n;j++){ if(ur[i]<j) ov+=saved[i][j]; }
    for(int j=0;j<n;j++){ int isin=0; for(int i=0;i<nu;i++) if(ur[i]==j) isin=1; if(isin) continue; for(int i=0;i<nu;i++){ if(j<ur[i]) ov+=saved[i][j]; } }
    int delta=nv-ov;
    int ntot=cur+delta;
    if(delta>=0 || (double)(xr()%1000000)/1000000.0 < exp((double)delta/T)){ cur=ntot; if(cur>best){best=cur; printf("it=%ld best=%d\n",it,best); fflush(stdout);} }
    else { /* undo move: apply same move again (involution) */
      doMove(r,c,s2);
    }
  }
  printf("FINAL %d\n",totalCount());
  printSq();
  return 0;
}
