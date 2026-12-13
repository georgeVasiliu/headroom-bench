#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int N;
static int L[24][24];
static int inv[24][24]; // inv[r][s]=col of symbol s in row r
static long long cij[24][24];
static long long total;

static long long paircount(int i,int j){
  // #2-cycles of f_j^{-1} f_i
  int pi[24];
  for(int c=0;c<N;c++) pi[c]=inv[j][L[i][c]];
  long long k=0;
  for(int c=0;c<N;c++) if(pi[c]!=c && pi[pi[c]]==c) k++;
  return k/2;
}
static void rebuild(void){
  total=0;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) inv[i][L[i][j]]=j;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ cij[i][j]=paircount(i,j); total+=cij[i][j]; }
}
static void recalc(int i){
  for(int k=0;k<N;k++) if(k!=i){ int a=i<k?i:k,b=i<k?k:i; cij[a][b]=paircount(a,b); }
}
static long long totalFrom(void){
  long long t=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) t+=cij[i][j]; return t;
}
