#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 32
int n;
int L[MAXN][MAXN], LT[MAXN][MAXN];
static unsigned long long rng_state=88172645463325252ULL;
static inline unsigned long long xr(){rng_state^=rng_state<<13;rng_state^=rng_state>>7;rng_state^=rng_state<<17;return rng_state;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}
static inline double rndd(){return (double)(xr()>>11)/9007199254740992.0;}

int lastcyc[MAXN], lastlen, lastr1, lastr2;

int trow(int A[MAXN][MAXN],int r1,int r2){
  static int pos[MAXN]; int c,d,s=0;
  for(c=0;c<n;c++) pos[A[r1][c]]=c;
  for(c=0;c<n;c++){d=pos[A[r2][c]]; if(d>c && pos[A[r2][d]]==c) s++;}
  return s;
}
int total(){
  int s=0,r1,r2;
  for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++) s+=trow(L,r1,r2);
  return s;
}
int pairsum(int A[MAXN][MAXN],int r){
  int s=0,k; for(k=0;k<n;k++) if(k!=r) s+=trow(A,r,k); return s;
}
int try_move(int A[MAXN][MAXN],int B[MAXN][MAXN],int r1,int r2){
  static int sig[MAXN],seen[MAXN],cyc[MAXN];
  static int cands[MAXN][MAXN]; static int cl[MAXN];
  int pos[MAXN],c,i,k;
  for(c=0;c<n;c++) pos[A[r1][c]]=c;
  for(c=0;c<n;c++) sig[c]=pos[A[r2][c]];
  for(c=0;c<n;c++) seen[c]=0;
  int ncand=0;
  for(c=0;c<n;c++) if(!seen[c]){
    int len=0; i=c;
    while(!seen[i]){seen[i]=1;cyc[len++]=i;i=sig[i];}
    if(len>=2){ memcpy(cands[ncand],cyc,sizeof(int)*len); cl[ncand]=len; ncand++; }
  }
  if(!ncand) return 0;
  k=rnd(ncand); int len=cl[k];
  lastlen=len; lastr1=r1; lastr2=r2;
  for(i=0;i<len;i++){int cc=cands[k][i]; lastcyc[i]=cc;
     int tmp=A[r1][cc];A[r1][cc]=A[r2][cc];A[r2][cc]=tmp;
     int x=B[cc][r1];B[cc][r1]=B[cc][r2];B[cc][r2]=x;}
  return 1;
}
void undo_move(int A[MAXN][MAXN],int B[MAXN][MAXN]){
  int i; int r1=lastr1,r2=lastr2;
  for(i=0;i<lastlen;i++){int cc=lastcyc[i];
     int tmp=A[r1][cc];A[r1][cc]=A[r2][cc];A[r2][cc]=tmp;
     int x=B[cc][r1];B[cc][r1]=B[cc][r2];B[cc][r2]=x;}
}
void transpose_all(){int i,j; for(i=0;i<n;i++)for(j=0;j<n;j++)LT[i][j]=L[j][i];}

int main(int argc,char**argv){
  n=atoi(argv[1]);
  const char*inp=argv[2]; const char*outp=argv[3];
  double tlim=atof(argv[4]); double T0=atof(argv[5]); double T1=atof(argv[6]);
  rng_state=argc>7?strtoull(argv[7],0,10):88172645463325252ULL;
  FILE*f=fopen(inp,"r"); int i,j;
  for(i=0;i<n;i++)for(j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"read err\n");return 1;}
  fclose(f);
  transpose_all();
  int cur=total(); int best=cur;
  static int bestL[MAXN][MAXN]; memcpy(bestL,L,sizeof(L));
  clock_t st=clock(); long long it=0;
  double T=T0;
  while(1){
    it++;
    if((it&1023)==0){
      double el=(double)(clock()-st)/CLOCKS_PER_SEC;
      if(el>tlim) break;
      {double fr=el/tlim; fr=fr*4.0-floor(fr*4.0); T=T0*pow(T1/T0,fr);}
      if((it&262143)==0){ int v=total(); if(v!=cur) cur=v; if(cur>best){best=cur;memcpy(bestL,L,sizeof(L));} }
    }
    int isrow = rnd(100)<70;
    int r1,r2;
    if(isrow){
      r1=rnd(n); r2=rnd(n); if(r1==r2) continue;
      int before=pairsum(L,r1)+pairsum(L,r2);
      if(!try_move(L,LT,r1,r2)) continue;
      int after=pairsum(L,r1)+pairsum(L,r2);
      int nt=cur-before+after; int d=nt-cur;
      if(d>=0 || rndd()<exp((double)d/T)){ cur=nt; }
      else undo_move(L,LT);
    } else {
      r1=rnd(n); r2=rnd(n); if(r1==r2) continue;
      int before=pairsum(LT,r1)+pairsum(LT,r2);
      if(!try_move(LT,L,r1,r2)) continue;
      int after=pairsum(LT,r1)+pairsum(LT,r2);
      int nt=cur-before+after; int d=nt-cur;
      if(d>=0 || rndd()<exp((double)d/T)){ cur=nt; }
      else undo_move(LT,L);
    }
    if(cur>best){
      best=cur; memcpy(bestL,L,sizeof(L));
      FILE*g=fopen(outp,"w");
      for(int a=0;a<n;a++){for(int b=0;b<n;b++) fprintf(g,"%d ",bestL[a][b]); fprintf(g,"\n");}
      fclose(g);
    }
  }
  FILE*fo=fopen(outp,"w");
  for(i=0;i<n;i++){for(j=0;j<n;j++) fprintf(fo,"%d ",bestL[i][j]); fprintf(fo,"\n");}
  fclose(fo);
  printf("best %d iters %lld\n",best,it);
  return 0;
}
