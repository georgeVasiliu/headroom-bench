#include <stdio.h>
#include <string.h>
#define N 650
static int C[N+1][N+1];
int main(){ fprintf(stderr,"a\n"); memset(C,0,sizeof(C)); fprintf(stderr,"b\n");
 int L[N+1]; for(int d=1;d<=N;d++) L[d]=N/d; fprintf(stderr,"c\n");
 for(int d=1;d<=N;d++){ int l=L[d]+1; for(int j=1;j*d<=N;j++) for(int j2=1;j2*d<=N;j2++){ int n=j*d,n2=j2*d; int mx=j>j2?j:j2; C[n][n2]+=l-mx; } }
 fprintf(stderr,"d %d\n",C[2][2]); return 0; }
