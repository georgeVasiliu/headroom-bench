#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
typedef unsigned long long ull;
static ll A[128]; static int N;
static ll S[20000],P[20000];
int cmpll(const void*x,const void*y){ll a=*(ll*)x,b=*(ll*)y;return a<b?-1:a>b;}
int countSums(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)S[c++]=A[i]+A[j];qsort(S,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(S[i]!=S[i-1])u++;return u;}
int countProds(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)P[c++]=A[i]*A[j];qsort(P,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(P[i]!=P[i-1])u++;return u;}
void report(const char*name){int s=countSums(),p=countProds();printf("%-40s sums=%d prods=%d score=%d\n",name,s,p,10100-s-p);}
int main(){return 0;}
