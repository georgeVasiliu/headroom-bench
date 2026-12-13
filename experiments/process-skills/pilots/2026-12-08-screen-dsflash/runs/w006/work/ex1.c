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
 // Family B: M * r^i
 for(int r=2;r<=6;r++){
   for(int L=2;L<=50;L++){ if(100%L)continue; int k=100/L;
     // M first L positive ints not divisible by r
     ll M[64];int c=0;for(ll v=1;c<L;v++)if(v%r)M[c++]=v;
     int ok=1;N=0;
     for(int mi=0;mi<L;mi++){ll x=M[mi];for(int i=0;i<k;i++){if(x>1000000000LL/(r)){ok=0;break;}A[N++]=x;x*=r;} if(!ok)break;}
     if(ok&&N==100){sprintf(nm,"Mfirst%dr=%d L=%d k=%d",r,r,L,k);report(nm);}
     // M arithmetic odd step: M = {1,3,...} fallback same for r=2 only; add step variants
     for(int st=1;st<=8;st+=2){ // M = {1+? } arithmetic with step st, not div by r
       c=0; for(ll v=1;c<L;v+=st) if(v%r) M[c++]=v;
       N=0;ok=1;for(int mi=0;mi<L;mi++){ll x=M[mi];for(int i=0;i<k;i++){if(x>1000000000LL/r){ok=0;break;}A[N++]=x;x*=r;}if(!ok)break;}
       if(ok&&N==100){sprintf(nm,"Mstep%d r=%d L=%d k=%d",st,r,L,k);report(nm);}
     }
   }
 }
 // Family A: grid i + j*M, i=0..a-1, j=0..b-1
 for(int a=2;a<=50;a++){ if(100%a)continue; int b=100/a;
   for(ll M=1;M<=200;M++){
     N=0;for(int j=0;j<b;j++)for(int i=0;i<a;i++)A[N++]=(i+1)+j*(a+M); // step a+M to keep distinct-ish
     // actually use spacing gap
     N=0;for(int j=0;j<b;j++)for(int i=0;i<a;i++)A[N++]=(i)+j*(a-1+M+1);
     sprintf(nm,"grid a=%d b=%d gap=%lld",a,b,M);report(nm);
   }
 }
 printf("BEST %s score=%d\n",bestname,best);
 return 0;
}
