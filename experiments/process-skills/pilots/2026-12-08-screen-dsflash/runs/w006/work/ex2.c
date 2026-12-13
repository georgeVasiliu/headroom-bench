#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static ll A[128]; static int N; static ll S[20000],P[20000];
int cmpll(const void*x,const void*y){ll a=*(ll*)x,b=*(ll*)y;return a<b?-1:a>b;}
int countSums(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)S[c++]=A[i]+A[j];qsort(S,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(S[i]!=S[i-1])u++;return u;}
int countProds(){int c=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)P[c++]=A[i]*A[j];qsort(P,c,sizeof(ll),cmpll);int u=1;for(int i=1;i<c;i++)if(P[i]!=P[i-1])u++;return u;}
int best=0; char bestname[256]; ll bestA[128];
void report(const char*name){int s=countSums(),p=countProds();int sc=10100-s-p;
 if(sc>best){best=sc;strcpy(bestname,name);memcpy(bestA,A,sizeof(A));printf("NEW BEST %-40s sums=%d prods=%d score=%d\n",name,s,p,sc);} }
int main(){
 char nm[256];
 printf("=== M first L odds, r=2 ===\n");
 for(int L=2;L<=50;L++){ if(100%L)continue; int k=100/L; ll M[64];int c=0;
   for(ll v=1;c<L;v+=2)M[c++]=v; int ok=1;N=0;
   for(int mi=0;mi<L;mi++){ll x=M[mi];for(int i=0;i<k;i++){if(x>1000000000LL/2){ok=0;break;}A[N++]=x;x*=2;}if(!ok)break;}
   if(ok&&N==100){int s=countSums(),p=countProds();printf("L=%3d k=%3d sums=%5d prods=%5d score=%d\n",L,k,s,p,10100-s-p);if(10100-s-p>best){best=10100-s-p;strcpy(bestname,"Mfirstodd");memcpy(bestA,A,sizeof(A));}}
 }
 printf("=== grid a x b, gap G ===\n");
 for(int a=2;a<=50;a++){ if(100%a)continue; int b=100/a;
   for(ll G=0;G<=300;G++){
     ll gap=a+G;
     N=0;for(int j=0;j<b;j++)for(int i=1;i<=a;i++)A[N++]=i+j*gap;
     int s=countSums(),p=countProds(),sc=10100-s-p;
     if(sc>best){best=sc;strcpy(bestname,nm);memcpy(bestA,A,sizeof(A));printf("NEW BEST grid a=%d b=%d gap=%lld sums=%d prods=%d score=%d\n",a,b,gap,s,p,sc);}
   }
 }
 printf("BEST %s score=%d\n",bestname,best);
 return 0;
}
