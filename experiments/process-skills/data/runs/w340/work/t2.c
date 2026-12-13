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
int Iof(int k){int tot=0,pos[M];
  for(int i=0;i<M;i++)for(int j=i+1;j<M;j++){
    for(int c=0;c<M;c++) pos[A[k][i][c]]=c;
    int c2=0;
    for(int x=0;x<M;x++){int y=A[k][j][pos[x]]; if(y!=x && A[k][j][pos[y]]==x) c2++;}
    tot+=c2/2;}
  return tot;}
int fixIJ(int I,int J){int pinv[M],qinv[M];
  for(int c=0;c<M;c++){pinv[A[3][J][c]]=c;qinv[A[2][J][c]]=c;}
  int t=0;
  for(int K=0;K<M;K++){int L=pinv[A[0][I][K]]; if(qinv[A[1][I][L]]==K) t++;}
  return t;}
int fullobj(){int t=0;
  for(int k=0;k<4;k++){sqI[k]=Iof(k);t+=sqI[k];}
  for(int I=0;I<M;I++)for(int J=0;J<M;J++){fixv[I][J]=fixIJ(I,J);t+=fixv[I][J];}
  return t;}
void moverow(int k){int r1=rnd(M), r2=rnd(M);
  while(r2==r1) r2=rnd(M);
  int pos2[M];
  for(int c=0;c<M;c++) pos2[A[k][r2][c]]=c;
  int start=rnd(M), c=start, n=0, cyc[M];
  do{ cyc[n++]=c; c=pos2[A[k][r1][c]]; }while(c!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int cc=cyc[t];int t1=A[k][r1][cc];A[k][r1][cc]=A[k][r2][cc];A[k][r2][cc]=t1;}}
void movecol(int k){int c1=rnd(M), c2=rnd(M);
  while(c2==c1) c2=rnd(M);
  int pos2[M];
  for(int r=0;r<M;r++) pos2[A[k][r][c2]]=r;
  int start=rnd(M), r=start, n=0, cyc[M];
  do{ cyc[n++]=r; r=pos2[A[k][r][c1]]; }while(r!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int rr=cyc[t];int t1=A[k][rr][c1];A[k][rr][c1]=A[k][rr][c2];A[k][rr][c2]=t1;}}
void save(const char*fn,int S[4][M][M]){FILE*f=fopen(fn,"w");
  for(int I=0;I<M;I++)for(int i=0;i<2;i++)for(int K=0;K<M;K++)for(int k=0;k<2;k++){
    int v=2*S[i*2+k][I][K]+((i+k)&1);
    fprintf(f,"%d%s",v,(K==M-1&&k==1)?"\n":" ");}
  fclose(f);}
int main(int argc,char**argv){
  long iters=argc>1?atol(argv[1]):200000;
  for(int k=0;k<4;k++)for(int i=0;i<M;i++)for(int j=0;j<M;j++)A[k][i][j]=(i+j)%M;
  cur=fullobj(); bestObj=cur; memcpy(best,A,sizeof(A));
  for(long it=0;it<iters;it++){
    double T=3.0*(1.0-(double)it/iters)+0.15;
    int k=rnd(4);
    int snap[M][M]; memcpy(snap,A[k],sizeof(snap));
    int osq=sqI[k];
    int ofix[M][M]; memcpy(ofix,fixv,sizeof(ofix));
    if(rnd(100)<70) moverow(k); else movecol(k);
    int chg[M]; for(int i=0;i<M;i++) chg[i]=memcmp(A[k][i],snap[i],sizeof(snap[i]))!=0;
    int nv=cur; int nsq=Iof(k); nv+=nsq-osq;
    int nfix[M][M];
    for(int I=0;I<M;I++)for(int J=0;J<M;J++){
      int aff = (k<=1)? chg[I] : chg[J];
      if(aff){nfix[I][J]=fixIJ(I,J); nv+=nfix[I][J]-fixv[I][J];}
    }
    // sanity

    if(nv>=cur || (double)(xr()%1000000)<1000000.0*exp((nv-cur)/T)){
      cur=nv; sqI[k]=nsq;
      for(int I=0;I<M;I++)for(int J=0;J<M;J++){int aff=(k<=1)?chg[I]:chg[J]; if(aff) fixv[I][J]=nfix[I][J];}
      if(cur>bestObj){bestObj=cur;memcpy(best,A,sizeof(A));}
    } else memcpy(A[k],snap,sizeof(snap));
  }
  printf("best %d (verify full %d)\n",bestObj,fullobj());
  save("t2_best.txt",best);
  return 0;}
