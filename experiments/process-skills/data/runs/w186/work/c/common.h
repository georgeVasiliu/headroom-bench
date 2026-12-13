#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 20
static int L[N][N];
static int kk[N][N]; // kk[i][j] = #2-cycles of permutation mapping row i->j
static int total;
static inline int count_pair(int i,int j){
  int perm[N];
  // sigma_i inverse: col of symbol a in row i
  int pos[N];
  for(int c=0;c<N;c++) pos[L[i][c]]=c;
  for(int a=0;a<N;a++) perm[a]=L[j][pos[a]];
  int cnt=0;
  for(int a=0;a<N;a++) if(perm[a]!=a && perm[perm[a]]==a) cnt++;
  return cnt/2;
}
static void recompute_all(void){
  total=0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    if(i==j){kk[i][j]=0;continue;}
    kk[i][j]=count_pair(i,j);
    if(i<j) total+=kk[i][j];
  }
}
static int valid(void){
  for(int i=0;i<N;i++){int s=0;for(int c=0;c<N;c++)s|=1<<L[i][c];if(s!=((1<<N)-1))return 0;}
  for(int c=0;c<N;c++){int s=0;for(int r=0;r<N;r++)s|=1<<L[r][c];if(s!=((1<<N)-1))return 0;}
  return 1;
}
static void printL(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int c=0;c<N;c++){if(c)fprintf(f," ");fprintf(f,"%d",L[i][c]);}fprintf(f,"\n");}
  fclose(f);
}
