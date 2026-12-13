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

static int countPair(int r1,int r2){
  int cnt=0;
  for(int z=0;z<n;z++){
    int w=L[r2][pos[r1][z]];
    if(w!=z && L[r2][pos[r1][w]]==z) cnt++;
  }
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
static void printSquare(void){ for(int r=0;r<n;r++){ for(int c=0;c<n;c++) printf("%d ",L[r][c]); printf("\n"); } }

/* trade move: choose symbols x<y, swap them in a union of cycles of rho */
static int Srows[24]; static int inS[24]; static int rho[24]; static int cycvis[24];

static long long applyMove(int x,int y){
  /* build rho: for each column c, rho[row of x at c] = row of y at c */
  for(int c=0;c<n;c++){ int rx=colpos[x][c], ry=colpos[y][c]; rho[rx]=ry; }
  /* decompose cycles */
  for(int r=0;r<n;r++) cycvis[r]=0;
  int ncyc=0;
  int cyc[24][24]; int cyclen[24];
  for(int r=0;r<n;r++){ if(!cycvis[r]){ int len=0; int cur=r; while(!cycvis[cur]){ cycvis[cur]=1; cyc[ncyc][len++]=cur; cur=rho[cur]; } if(cur!=r){fprintf(stderr,"rho not perm\n");exit(1);} cyclen[ncyc]=len; ncyc++; } }
  /* choose subset */
  int cnt=0;
  for(int i=0;i<ncyc;i++){ if(rndint(2)){ for(int j=0;j<cyclen[i];j++){ int r=cyc[i][j]; if(!inS[r]){inS[r]=1;Srows[cnt++]=r;} } } }
  if(cnt==0){ /* force at least one cycle */ int i=rndint(ncyc); for(int j=0;j<cyclen[i];j++){ int r=cyc[i][j]; if(!inS[r]){inS[r]=1;Srows[cnt++]=r;} } }
  /* perform swap in those rows */
  for(int i=0;i<cnt;i++){ int r=Srows[i]; int c1=pos[r][x], c2=pos[r][y];
     L[r][c1]=y; L[r][c2]=x; pos[r][x]=c2; pos[r][y]=c1; colpos[x][c2]=r; colpos[y][c1]=r; inS[r]=0; }
  /* recompute k for pairs involving S */
  for(int i=0;i<cnt;i++){ int r=Srows[i];
    for(int s=0;s<n;s++){ if(s==r) continue; int v=countPair(r,s); k[r][s]=k[s][r]=v; }
  }
  return 0;
}

int main(int argc,char**argv){
  if(argc<8){ fprintf(stderr,"usage: sa n seed input out iterations T0 T1\n"); return 1; }
  n=atoi(argv[1]); rngstate=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  loadSquare(argv[3]);
  long long iters=atoll(argv[5]);
  double T0=atof(argv[6]), T1=atof(argv[7]);
  saveSquare(argv[4]);
  long long best=total(); long long cur=best;
  fprintf(stderr,"start total=%lld\n",best);
  for(long long it=0; it<iters; it++){
    double frac=(double)it/(double)iters;
    double T=T0*pow(T1/T0,frac);
    int x=rndint(n), y=rndint(n); while(y==x) y=rndint(n);
    if(x>y){int t=x;x=y;y=t;}
    /* snapshot for revert: rows changed unknown before; store L and pos of affected rows */
    /* simpler: recompute after move by applying inverse later. We save affected rows info */
    /* We'll copy whole arrays (n<=24 -> cheap enough) */
    static int Lsave[24][24], possave[24][24], colpossave[24][24];
    memcpy(Lsave,L,sizeof(L)); memcpy(possave,pos,sizeof(pos)); memcpy(colpossave,colpos,sizeof(colpos));
    applyMove(x,y);
    long long nt=total();
    long long delta=nt-cur;
    if(delta>=0 || (T>1e-9 && (double)rnd()/18446744073709551616.0 < exp((double)delta/T))){
      cur=nt;
      if(cur>best){ best=cur; saveSquare(argv[4]); fprintf(stderr,"it=%lld best=%lld\n",it,best); }
    } else {
      memcpy(L,Lsave,sizeof(L)); memcpy(pos,possave,sizeof(pos)); memcpy(colpos,colpossave,sizeof(colpos));
      /* restore k */
      rebuildK();
    }
  }
  fprintf(stderr,"final best=%lld\n",best);
  saveSquare(argv[4]);
  return 0;
}
