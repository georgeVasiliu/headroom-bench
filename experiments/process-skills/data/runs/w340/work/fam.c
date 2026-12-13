#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define M 10
int A[4][M][M];
int best[4][M][M];
int bestObj=-1;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

int perm[M],tmp[M];
int I_of(int k){
  // sum over pairs of rows of #2-cycles of sigma = A[J] o A[I]^-1
  int tot=0;
  for(int i=0;i<M;i++)for(int j=i+1;j<M;j++){
    // sigma[x] = A[k][j][ pos of x in row i ]
    int pos[M];
    for(int c=0;c<M;c++) pos[A[k][i][c]]=c;
    int c2=0;
    for(int x=0;x<M;x++){
      int y=A[k][j][pos[x]];
      int z=A[k][j][pos[y]];
      if(z==x && y!=x) c2++;
    }
    tot+=c2/2;
  }
  return tot;
}
int X4(){
  int tot=0;
  for(int I=0;I<M;I++)for(int J=0;J<M;J++){
    // rho(K) = inv(A11[J])[A00[I][K]]
    // condition: A01[I][rho(K)] == A10[J][K]
    // equivalently: inv(A10[J])[A01[I][rho(K)]] == K
    int pinv[M],qinv[M];
    for(int c=0;c<M;c++){pinv[A[3][J][c]]=c;qinv[A[2][J][c]]=c;}
    for(int K=0;K<M;K++){
      int L=pinv[A[0][I][K]];
      if(qinv[A[1][I][L]]==K) tot++;
    }
  }
  return tot;
}
int obj(){
  int t=0;
  for(int k=0;k<4;k++) t+=I_of(k);
  t+=X4();
  return t;
}
// apply a random 2-row cycle trade on square k; returns cycle columns count
void moverow(int k){
  int r1=rnd(M), r2=rnd(M);
  while(r2==r1) r2=rnd(M);
  // graph: columns c -> pair (A[r1][c], A[r2][c]); next column: where A[r2][c']==A[r1][c]
  int pos2[M];
  for(int c=0;c<M;c++) pos2[A[k][r2][c]]=c;
  int start=rnd(M);
  int cyc[M],n=0,c=start;
  do{ cyc[n++]=c; int a=A[k][r1][c]; c=pos2[a]; }while(c!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int cc=cyc[t];int t1=A[k][r1][cc];A[k][r1][cc]=A[k][r2][cc];A[k][r2][cc]=t1;}
}
void movecol(int k){
  int c1=rnd(M), c2=rnd(M);
  while(c2==c1) c2=rnd(M);
  int pos2[M];
  for(int r=0;r<M;r++) pos2[A[k][r][c2]]=r;
  int start=rnd(M);
  int cyc[M],n=0,r=start;
  do{ cyc[n++]=r; int a=A[k][r][c1]; r=pos2[a]; }while(r!=start && n<M);
  if(n<2) return;
  for(int t=0;t<n;t++){int rr=cyc[t];int t1=A[k][rr][c1];A[k][rr][c1]=A[k][rr][c2];A[k][rr][c2]=t1;}
}

void writeout(const char* fn, int S[4][M][M]){
  // build order 20 square
  FILE*f=fopen(fn,"w");
  for(int I=0;I<M;I++)for(int i=0;i<2;i++){
    for(int K=0;K<M;K++)for(int k=0;k<2;k++){
      int blk=i*2+k; // block index: (i,k) -> k index mapping
      // blocks: (0,0)=0,(0,1)=1,(1,0)=2,(1,1)=3
      int s=S[blk][I][K];
      int v=2*s+((i+k)&1);
      fprintf(f,"%d%s",v, (K==M-1&&k==1)?"\n":" ");
    }
  }
  fclose(f);
}
int main(int argc,char**argv){
  long iters = argc>1? atol(argv[1]) : 5000000;
  int mode = argc>2? atoi(argv[2]) : 0;
  // init: random latin squares via cyclic
  for(int k=0;k<4;k++)for(int i=0;i<M;i++)for(int j=0;j<M;j++) A[k][i][j]=(i+j)%M;
  if(mode==1){ // start from dihedral tables
    int els[2*M],idx[2][M];
    for(int i=0;i<2;i++)for(int j=0;j<M;j++){idx[i][j]=i*M+j;}
    int mul(int i,int a,int j,int b){return (i+j)%2==0? idx[0][(a+b)%M] : idx[1][(a-b%M+M)%M];}
    for(int k=0;k<4;k++)for(int r=0;r<M;r++)for(int c=0;c<M;c++){
      int i=r/M,a=r%M,j=c/M,b=c%M;
      int v = ((i+j)%2==0)? ((a+b)%M) : ((a-b+M)%M);
      A[k][r][c]=v;
    }
  }
  int cur=obj();
  bestObj=cur; memcpy(best,A,sizeof(A));
  double T=3.0;
  for(long it=0;it<iters;it++){
    if(it%100000==0){T=3.0*(1.0-(double)it/iters)+0.15;}
    int k=rnd(4);
    int save[2][M]; int r1=-1,r2=-1,c1=-1,c2=-1;
    // snapshot rows/cols of square k
    int typ = rnd(100)<70?0:1;
    int snap[M][M]; memcpy(snap,A[k],sizeof(snap));
    if(typ==0) moverow(k); else movecol(k);
    int nv=obj();
    if(nv>=cur || (xr()%1000000) < (unsigned long long)(1000000.0*exp((nv-cur)/T))){
      cur=nv;
      if(cur>bestObj){bestObj=cur;memcpy(best,A,sizeof(A));}
    } else {
      memcpy(A[k],snap,sizeof(snap));
    }
  }
  printf("best %d\n",bestObj);
  writeout("fam_best.txt",best);
  FILE*f=fopen("fam_best_fmt.txt","w");
  for(int k=0;k<4;k++){for(int i=0;i<M;i++){for(int j=0;j<M;j++)fprintf(f,"%d ",best[k][i][j]);fprintf(f,"\n");}fprintf(f,"\n");}
  fclose(f);
  return 0;
}
