#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int p=179;
static int leg[179];
static long long energy(int*a,int n){long long E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(){
 // legendre symbol
 for(int i=1;i<p;i++){
   long long x=1; int e=(p-1)/2;
   for(int j=0;j<e;j++) x=(x*i)%p;
   leg[i]=(x==1)?1:-1;
 }
 for(int a0=1;a0>=-1;a0-=2){
   int base[179];
   base[0]=a0;
   for(int i=1;i<p;i++)base[i]=leg[i];
   long long best=1e18; int bestr=0,bestd=0; int bestseq[178];
   for(int r=0;r<p;r++){
     int rot[179];
     for(int i=0;i<p;i++)rot[i]=base[(i+r)%p];
     for(int d=0;d<p;d++){
       int seq[178];int t=0;
       for(int i=0;i<p;i++) if(i!=d) seq[t++]=rot[i];
       long long E=energy(seq,N);
       if(E<best){best=E;bestr=r;bestd=d;memcpy(bestseq,seq,sizeof(seq));}
     }
   }
   printf("a0=%d bestE=%lld r=%d d=%d F=%.4f\n",a0,best,31684.0/(2.0*best),bestr,bestd);
   for(int i=0;i<N;i++)putchar(bestseq[i]>0?'+':'-');putchar('\n');
 }
 return 0;
}
