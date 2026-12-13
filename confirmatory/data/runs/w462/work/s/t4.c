#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define N 178
static int a[N],C[N]; static long E;
void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;}}
void deltas(int *D){for(int j=0;j<N;j++){int m=j<N-1-j?j:N-1-j;int g=0,c2=0,k;
 for(k=1;k<=m;k++){int x=a[j-k],y=a[j+k];g+=C[k]*(x+y);c2+=(x==y);}
 if(j>m){for(k=m+1;k<=j;k++)g+=C[k]*a[j-k];}else{for(k=m+1;k<N-j;k++)g+=C[k]*a[j+k];}
 D[j]=-4*a[j]*g+16*c2+4*(j>m?2*j-(N-1):(N-1)-2*j);}}
void apply(int j,int dj){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];C[k]+=-2*aj*s;}a[j]=-aj;E+=dj;}
int main(){
 int D[N];
 srand(9); for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1; recompute();
 for(int t=0;t<20000;t++){deltas(D);int j=rand()%N;apply(j,D[j]);}
 long Ei=E; recompute(); printf("incremental=%ld exact=%ld %s\n",Ei,E,Ei==E?"OK":"BAD");
 /* steepest descent stats */
 long sum=0,mn=1L<<50,mx=0;
 for(int r=0;r<300;r++){
   for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1; recompute();
   for(;;){deltas(D);int bd=0,bj=-1;for(int j=0;j<N;j++)if(D[j]<bd){bd=D[j];bj=j;}
     if(bj<0)break; apply(bj,bd);}
   sum+=E; if(E<mn)mn=E; if(E>mx)mx=E;
 }
 printf("descent local optima: mean=%.1f min=%ld max=%ld\n",(double)sum/300,mn,mx);
 return 0;}
