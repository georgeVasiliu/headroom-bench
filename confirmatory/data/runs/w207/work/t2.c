#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int a[N], C[N];
static int W[N], S[N];
static void init(){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
}
static void computeD(){
  memset(W,0,sizeof(int)*N); memset(S,0,sizeof(int)*N);
  for(int k=1;k<N;k++){
    int ck=C[k];
    for(int i=0;i+k<N;i++) W[i]+=ck*a[i+k];
    for(int i=k;i<N;i++) W[i]+=ck*a[i-k];
    for(int i=k;i+k<N;i++) S[i]+=a[i-k]*a[i+k];
  }
}
int main(){for(int i=0;i<N;i++)a[i]=(i&1)?1:-1;init();computeD();
 printf("ok %d %d %d\n",W[0],S[5],W[19]);}
