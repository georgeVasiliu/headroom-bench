#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20
int L[N][N], LT[N][N];
int posr[N][N], posc[N][N];
int c2[N][N];
long total;

static inline int cnt2(int r,int s){
  int cnt=0;
  const int*pr=posr[r]; const int*Ls=L[s]; const int*L2=L[s];
  for(int v=0;v<N;v++){ int w=Ls[pr[v]]; if(w!=v && L2[pr[w]]==v) cnt++; }
  return cnt/2;
}
void fullscore(){
  total=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){ int x=cnt2(r,s); c2[r][s]=c2[s][r]=x; total+=x; }
}
void buildpos(){
  for(int r=0;r<N;r++)for(int v=0;v<N;v++)posr[r][v]=-1;
  for(int c=0;c<N;c++)for(int v=0;v<N;v++)posc[c][v]=-1;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){ int v=L[r][c]; posr[r][v]=c; posc[c][v]=r; LT[c][r]=v; }
}
void dump(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ fprintf(f,"%d%c",L[r][c], c==N-1?'\n':' ');} }
  fclose(f);
}

/* ---- order-m latin square enumeration (reduced) ---- */
int m;
int P[12][12];
int cols[12][12];
int bestI, bestP[12][12];
long ncount=0;

int score_small(int k){ /* intercalates of P[0..k-1][0..m-1] */
  int t=0;
  for(int r=0;r<k;r++)for(int s=r+1;s<k;s++){
    /* sigma(x) = P[s][col of x in row r] */
    int pos[12];
    for(int c=0;c<m;c++)pos[P[r][c]]=c;
    for(int v=0;v<m;v++){ int w=P[s][pos[v]]; if(w!=v&&P[s][pos[w]]==v) t++; }
  }
  return t/2;
}
void rec(int r){
  if(r==m){ ncount++; int sc=score_small(m); if(sc>bestI){ bestI=sc; memcpy(bestP,P,sizeof(P)); } return; }
  /* enumerate permutations of 0..m-1 */
  int idx[12];
  for(int i=0;i<m;i++)idx[i]=i;
  /* simple recursive perm gen */
  /* use next_permutation-like loop */
  while(1){
    int ok=1;
    for(int c=0;c<m;c++){ if(cols[c][idx[c]]){ok=0;break;} }
    if(ok){
      for(int c=0;c<m;c++){ P[r][c]=idx[c]; cols[c][idx[c]]=1; }
      rec(r+1);
      for(int c=0;c<m;c++){ cols[c][idx[c]]=0; }
    }
    /* next permutation */
    int i=m-2; while(i>=0&&idx[i]>idx[i+1])i--;
    if(i<0)break;
    int j=m-1; while(idx[j]<idx[i])j--;
    int t=idx[i];idx[i]=idx[j];idx[j]=t;
    for(int a=i+1,b=m-1;a<b;a++,b--){t=idx[a];idx[a]=idx[b];idx[b]=t;}
  }
}

/* ---- constructions ---- */
/* L[(x,i)][(y,j)] = (x^y^alpha[i][j]) + (1<<a) * ((psi[i][j]+h(x,y)) % mm) */
void build_family(int a,int mm,int psi[12][12],int alpha[12][12][4],int useh){
  int A=1<<a;
  for(int x=0;x<A;x++)for(int i=0;i<mm;i++){
    int r=i*A+x;
    for(int y=0;y<A;y++)for(int j=0;j<mm;j++){
      int cc=j*A+y;
      int s1=(psi[i][j]+(useh?(x*y)%mm:0))%mm;
      int s2=(x^y^(alpha?alpha[i][j][x]:0))%A;
      L[r][cc]=s1*A+s2;
    }
  }
  buildpos();
}

int islatin(){
  for(int r=0;r<N;r++){ int seen[32]={0}; for(int c=0;c<N;c++){int v=L[r][c]; if(seen[v])return 0; seen[v]=1;} }
  for(int c=0;c<N;c++){ int seen[32]={0}; for(int r=0;r<N;r++){int v=L[r][c]; if(seen[v])return 0; seen[v]=1;} }
  return 1;
}

int main(int argc,char**argv){
  /* find best order-5 latin square */
  m=5; memset(cols,0,sizeof(cols)); bestI=-1; rec(0);
  printf("order5: count=%ld bestI=%d\n",ncount,bestI);
  for(int i=0;i<5;i++){for(int j=0;j<5;j++)printf("%d ",bestP[i][j]);printf("\n");}
  /* order 6,7,8 for calibration */

  int psi[12][12];
  memcpy(psi,bestP,sizeof(bestP));
  build_family(2,5,psi,NULL,0);
  printf("latin=%d\n",islatin());
  fullscore(); printf("family a=2 m=5 score=%ld\n",total);
  dump("cand_a2.txt");
  return 0;
}
