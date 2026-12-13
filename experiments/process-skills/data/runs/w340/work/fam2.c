#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define M 10
int A[4][M][M];
int best[4][M][M];
int bestObj=-1;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

int sqI[4];
int fixv[M][M];
int cur;

int Iof(int k){
  int tot=0,pos[M];
  for(int i=0;i<M;i++)for(int j=i+1;j<M;j++){
    for(int c=0;c<M;c++) pos[A[k][i][c]]=c;
    int c2=0;
    for(int x=0;x<M;x++){
      int y=A[k][j][pos[x]];
      if(y!=x && A[k][j][pos[y]]==x) c2++;
    }
    tot+=c2/2;
  }
  return tot;
}
int fixIJ(int I,int J){
  int pinv[M],qinv[M];
  for(int c=0;c<M;c++){pinv[A[3][J][c]]=c;qinv[A[2][J][c]]=c;}
  int t=0;
  for(int K=0;K<M;K++){
    int L=pinv[A[0][I][K]];
    if(qinv[A[1][I][L]]==K) t++;
  }
  return t;
}
int fullobj(){
  int t=0;
  for(int k=0;k<4;k++){sqI[k]=Iof(k);t+=sqI[k];}
  for(int I=0;I<M;I++)for(int J=0;J<M;J++){fixv[I][J]=fixIJ(I,J);t+=fixv[I][J];}
  return t;
}
void moverow(int k){
  int r1=rnd(M), r2=rnd(M);
  while(r2==r1) r2=rnd(M);
  int pos2[M];
  for(int c=0;c<M;c++) pos2[A[k][r2][c]]=c;
  int start=rnd(M), c=start, n=0, cyc[M];
  do{ cyc[n++]=c; c=pos2[A[k][r1][c]]; }while(c!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int cc=cyc[t];int t1=A[k][r1][cc];A[k][r1][cc]=A[k][r2][cc];A[k][r2][cc]=t1;}
}
void movecol(int k){
  int c1=rnd(M), c2=rnd(M);
  while(c2==c1) c2=rnd(M);
  int pos2[M];
  for(int r=0;r<M;r++) pos2[A[k][r][c2]]=r;
  int start=rnd(M), r=start, n=0, cyc[M];
  do{ cyc[n++]=r; r=pos2[A[k][r][c1]]; }while(r!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int rr=cyc[t];int t1=A[k][rr][c1];A[k][rr][c1]=A[k][rr][c2];A[k][rr][c2]=t1;}
}
void movesym(int k){
  int s1=rnd(M),s2=rnd(M); if(s1==s2) return;
  for(int i=0;i<M;i++)for(int j=0;j<M;j++){
    if(A[k][i][j]==s1) A[k][i][j]=s2; else if(A[k][i][j]==s2) A[k][i][j]=s1;
  }
}
void save(const char*fn,int S[4][M][M]){
  FILE*f=fopen(fn,"w");
  for(int I=0;I<M;I++)for(int i=0;i<2;i++){
    for(int K=0;K<M;K++)for(int k=0;k<2;k++){
      int v=2*S[i*2+k][I][K]+((i+k)&1);
      fprintf(f,"%d%s",v,(K==M-1&&k==1)?"\n":" ");
    }
  }
  fclose(f);
}
int main(int argc,char**argv){
  long iters = argc>1? atol(argv[1]) : 5000000;
  if(argc>2) rs=strtoull(argv[2],0,10);
  int restarts = argc>3? atoi(argv[3]) : 1;
  for(int rr=0;rr<restarts;rr++){
    for(int k=0;k<4;k++)for(int i=0;i<M;i++)for(int j=0;j<M;j++) A[k][i][j]=(i+j)%M;
    // random row/col/symbol scrambling to diversify
    for(int k=0;k<4;k++){
      int rp[M];for(int i=0;i<M;i++)rp[i]=i;
      for(int i=M-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
      int cp[M];for(int i=0;i<M;i++)cp[i]=i;
      for(int i=M-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
      int sp[M];for(int i=0;i<M;i++)sp[i]=i;
      for(int i=M-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
      int T[M][M];
      for(int i=0;i<M;i++)for(int j=0;j<M;j++) T[i][j]=sp[A[k][rp[i]][cp[j]]];
      memcpy(A[k],T,sizeof(T));
    }
    cur=fullobj();
    if(cur>bestObj){bestObj=cur;memcpy(best,A,sizeof(A));save("fam2_best.txt",best);}
    long per = iters/restarts;
    for(long it=0;it<per;it++){
      double frac=(double)(it% (per/5+1))/(double)(per/5+1);
      double T=4.0*(1.0-frac)+0.2;
      int k=rnd(4);
      int snap[M][M]; memcpy(snap,A[k],sizeof(snap));
      int osq=sqI[k]; int ofix[M][M]; memcpy(ofix,fixv,sizeof(ofix));
      int typ=rnd(100);
      if(typ<60) moverow(k); else if(typ<90) movecol(k); else movesym(k);
      // recompute affected
      int nv=cur;
      int nsq=Iof(k);
      nv += nsq-osq;
      // affected rows: those changed. Determine changed rows of square k by comparing
      // simpler: recompute all fix rows where square k contributes rows; square k index: 0->r00 (I),1->r01(I),2->r10(J),3->r11(J)
      // we recompute fixv for all I,J if typ sym else for rows changed
      int chg[M]; memset(chg,0,sizeof(chg));
      if(typ>=90){ for(int i=0;i<M;i++) chg[i]=1; }
      else{
        for(int i=0;i<M;i++) if(memcmp(A[k][i],snap[i],sizeof(snap[i]))) chg[i]=1;
      }
      int nfix[M][M];
      for(int I=0;I<M;I++)for(int J=0;J<M;J++){
        int aff=0;
        if(k==0||k==1){ if(chg[I]) aff=1; } else { if(chg[J]) aff=1; }
        if(aff){ nfix[I][J]=fixIJ(I,J); nv+= nfix[I][J]-fixv[I][J]; }
      }
      if(nv>=cur || (double)(xr()%1000000) < 1000000.0*exp((nv-cur)/T)){
        cur=nv; sqI[k]=nsq;
        for(int I=0;I<M;I++)for(int J=0;J<M;J++){
          int aff=0;
          if(k==0||k==1){ if(chg[I]) aff=1; } else { if(chg[J]) aff=1; }
          if(aff) fixv[I][J]=nfix[I][J];
        }
        if(cur>bestObj){bestObj=cur;memcpy(best,A,sizeof(A));save("fam2_best.txt",best);}
      } else {
        memcpy(A[k],snap,sizeof(snap));
      }
    }
    printf("restart %d done best %d\n",rr,bestObj); fflush(stdout);
  }
  printf("BEST %d\n",bestObj);
  save("fam2_best.txt",best);
  return 0;
}
