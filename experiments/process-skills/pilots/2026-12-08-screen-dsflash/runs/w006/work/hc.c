#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef long long ll;
static ll A[128]; static int N; static ll S[20000],P[20000];
static int L=20,K=5,R=2; static ll M[64];
int cmpll(const void*x,const void*y){ll a=*(ll*)x,b=*(ll*)y;return a<b?-1:a>b;}
int countSums(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)S[c++]=A[i]+A[j];qsort(S,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(S[i]!=S[i-1])u++;return u;}
int countProds(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)P[c++]=A[i]*A[j];qsort(P,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(P[i]!=P[i-1])u++;return u;}
void BUILD(){int ok=1;N=0;for(int mi=0;mi<L;mi++){ll x=M[mi];for(int e=0;e<K;e++){if(x>1000000000LL/R&&e<K-1){ok=0;break;}A[N++]=x;x*=R;}if(!ok)break;}}
int EVAL(){BUILD(); if(N!=100) return -100000; int s=countSums(),p=countProds(); return 10100-s-p;}
static unsigned long long rng=123456789ULL;
unsigned long long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
int main(int argc,char**argv){
 ll init[64]={39,63,15,7,5,33,13,49,55,21,65,9,27,45,75,1,25,35,11,3};
 memcpy(M,init,sizeof(init));
 int best=EVAL(); ll bestM[64]; memcpy(bestM,M,sizeof(M));
 int cur=best;
 int steps=atoi(argv[1]);
 for(int it=0;it<steps;it++){
   int idx=xr()%L; ll old=M[idx];
   ll nv=1+xr()%400; if(nv%R==0)nv++;
   int dup=0;for(int j=0;j<L;j++)if(j!=idx&&M[j]==nv)dup=1;
   if(dup)continue;
   M[idx]=nv; int val=EVAL();
   if(val>=cur){cur=val;if(val>best){best=val;memcpy(bestM,M,sizeof(M));}}
   else M[idx]=old;
 }
 printf("BEST %d\nM:",best); for(int i=0;i<L;i++)printf(" %lld",bestM[i]); printf("\n");
 memcpy(M,bestM,sizeof(M)); BUILD();
 for(int i=0;i<100;i++)printf("%lld\n",A[i]);
 return 0;
}
