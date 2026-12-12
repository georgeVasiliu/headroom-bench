#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n;
static int L[24][24], pos[24][24], colpos[24][24];
static int k[24][24];
static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static int countPair(int r1,int r2){
  int cnt=0;
  for(int z=0;z<n;z++){ int w=L[r2][pos[r1][z]]; if(w!=z && L[r2][pos[r1][w]]==z) cnt++; }
  return cnt/2;
}
static long long total(void){ long long t=0; for(int r=0;r<n;r++) for(int s=r+1;s<n;s++) t+=k[r][s]; return t; }
static void rebuildK(void){ for(int r=0;r<n;r++){ k[r][r]=0; for(int s=r+1;s<n;s++){ int v=countPair(r,s); k[r][s]=k[s][r]=v; } } }
static void loadSquare(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);}
  for(int r=0;r<n;r++) for(int c=0;c<n;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad file\n");exit(1);} }
  fclose(f);
  for(int r=0;r<n;r++) for(int c=0;c<n;c++){ pos[r][L[r][c]]=c; colpos[L[r][c]][c]=r; }
  rebuildK();
}
static void saveSquare(const char*fn){
  FILE*f=fopen(fn,"w"); for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c)fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f);} fclose(f);
}
/* ---- move family 1: swap symbols x,y in a union of cycles of rho on rows ---- */
static int Srows[24], inS[24], rho[24], cycvis[24], cyc[24][24], cyclen[24];
static int buildCycles(int *perm,int *outset){
  for(int r=0;r<n;r++) cycvis[r]=0;
  int ncyc=0;
  for(int r=0;r<n;r++) if(!cycvis[r]){ int len=0,cur=r; while(!cycvis[cur]){ cycvis[cur]=1; cyc[ncyc][len++]=cur; cur=perm[cur]; } cyclen[ncyc]=len; ncyc++; }
  int cnt=0;
  for(int i=0;i<ncyc;i++) if(rndint(2)) for(int j=0;j<cyclen[i];j++){ int r=cyc[i][j]; if(!inS[r]){inS[r]=1;outset[cnt++]=r;} }
  if(cnt==0){ int i=rndint(ncyc); for(int j=0;j<cyclen[i];j++){ int r=cyc[i][j]; if(!inS[r]){inS[r]=1;outset[cnt++]=r;} } }
  return cnt;
}
static void moveSymSwap(void){
  int x=rndint(n), y=rndint(n); while(y==x) y=rndint(n);
  for(int c=0;c<n;c++) rho[colpos[x][c]]=colpos[y][c];
  int cnt=buildCycles(rho,Srows);
  for(int i=0;i<cnt;i++){ int r=Srows[i]; int c1=pos[r][x], c2=pos[r][y];
    L[r][c1]=y; L[r][c2]=x; pos[r][x]=c2; pos[r][y]=c1; colpos[x][c2]=r; colpos[y][c1]=r; inS[r]=0; }
  for(int i=0;i<cnt;i++){ int r=Srows[i]; for(int s=0;s<n;s++){ if(s==r) continue; int v=countPair(r,s); k[r][s]=k[s][r]=v; } }
}
/* ---- move family 2: swap rows x,y in a union of cycles (conjugate) ---- */
static int Scols[24];
static void moveRowSwap(void){
  int x=rndint(n), y=rndint(n); while(y==x) y=rndint(n);
  /* perm on columns: for each symbol, column of x-th row?  use: for each symbol z, perm[colpos? ] */
  /* rows x,y: for each column c, symbol L[x][c];  rho2[c] = pos[y][L[x][c]]  */
  for(int c=0;c<n;c++) rho[c]=pos[y][L[x][c]];
  int cnt=buildCycles(rho,Scols);
  for(int i=0;i<cnt;i++){ int c=Scols[i]; int a=L[x][c], b=L[y][c];
    L[x][c]=b; L[y][c]=a; pos[x][b]=c; pos[y][a]=c; colpos[a][c]=y; colpos[b][c]=x; inS[c]=0; }
  /* recompute k for pairs involving rows x or y */
  for(int r=0;r<n;r++){ if(r==x||r==y) continue; int v=countPair(x,r); k[x][r]=k[r][x]=v; v=countPair(y,r); k[y][r]=k[r][y]=v; }
  k[x][y]=k[y][x]=countPair(x,y);
}

int main(int argc,char**argv){
  if(argc<8){ fprintf(stderr,"usage: sa2 n seed input out iters T0 T1\n"); return 1; }
  n=atoi(argv[1]); rngstate=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  loadSquare(argv[3]);
  long long iters=atoll(argv[5]);
  double T0=atof(argv[6]), T1=atof(argv[7]);
  long long best=total(), cur=best;
  saveSquare(argv[4]);
  static int Lsave[24][24], possave[24][24], colpossave[24][24];
  for(long long it=0; it<iters; it++){
    double frac=(double)(it%1000000)/1000000.0;
    double T=T0*pow(T1/T0,frac);
    memcpy(Lsave,L,sizeof(L)); memcpy(possave,pos,sizeof(pos)); memcpy(colpossave,colpos,sizeof(colpos));
    if(rndint(2)) moveSymSwap(); else moveRowSwap();
    long long nt=total();
    long long delta=nt-cur;
    if(delta>=0 || rndd()<exp((double)delta/T)){ cur=nt; if(cur>best){best=cur; saveSquare(argv[4]);} }
    else { memcpy(L,Lsave,sizeof(L)); memcpy(pos,possave,sizeof(pos)); memcpy(colpos,colpossave,sizeof(colpos)); rebuildK(); }
  }
  fprintf(stderr,"best=%lld\n",best);
  saveSquare(argv[4]);
  return 0;
}
