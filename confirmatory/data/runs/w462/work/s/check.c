#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N],C[N]; long E;
void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;}}
int main(){srand(3);for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;recompute();long E0=E;
 int bad=0;
 for(int j=0;j<N;j++){int m=j<N-1-j?j:N-1-j;int g=0,c2=0;
  for(int k=1;k<=m;k++){int x=a[j-k],y=a[j+k];g+=C[k]*(x+y);c2+=(x==y);}
  if(j>m){for(int k=m+1;k<=j;k++) g+=C[k]*a[j-k];} else {for(int k=m+1;k<N-j;k++) g+=C[k]*a[j+k];}
  int d=-4*a[j]*g+16*c2+4*(j>m?2*j-(N-1):(N-1)-2*j);
  a[j]=-a[j];recompute();if(E-E0!=d){printf("BAD j=%d d=%d act=%ld\n",j,d,E-E0);bad=1;}a[j]=-a[j];recompute();}
 printf(bad?"FAIL\n":"ALL OK E0=%ld\n",E0);return 0;}
