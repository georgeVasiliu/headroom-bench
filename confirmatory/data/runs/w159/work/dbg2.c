#include <stdio.h>
#include <stdlib.h>
#ifndef N
#define N 8
#endif
int a[N],C[N],D[2*N-1],P[N];
static void bruteC(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static void bruteD(void){for(int s=0;s<2*N-1;s++){int c=0;for(int i=0;i<N;i++){int j=s-i;if(j>=0&&j<N)c+=a[i]*a[j];}D[s]=c;}}
static void bruteP(void){for(int j=0;j<N;j++){int c=0;for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];c+=C[k]*s;}P[j]=c;}}
int main(void){
  srand(3);
  for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
  bruteC();bruteD();bruteP();
  int m=N/2; int am=a[m];
  int nP[N];
  for(int j=0;j<N;j++){
    if(j==m) nP[j]=P[j]-2*am*(N-2+D[2*m]);
    else{
      int a2mj=(2*m-j>=0&&2*m-j<N)?a[2*m-j]:0;
      nP[j]=P[j]-4*am*C[abs(j-m)]-2*am*D[m+j]+8*a[j]+4*a2mj;
    }
  }
  a[m]=-am;
  bruteC();bruteD();bruteP();
  for(int j=0;j<N;j++) printf("j=%d newP=%d formula=%d\n",j,nP[j],P[j]);
}
