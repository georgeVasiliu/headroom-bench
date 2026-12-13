#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int N=2;
static int8_t a[4];
static int C[4], R[10], P[4];
static inline int av(int i){ return (i>=1 && i<=N) ? a[i] : 0; }
static void bruteAll(void){
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[m]*a[j]; } R[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++){ int t=av(j+k)+av(j-k); s+=C[k]*t; } P[j]=s; }
}
int main(void){
    a[1]=1; a[2]=1; bruteAll();
    printf("C1=%d R3=%d P1=%d P2=%d\n",C[1],R[3],P[1],P[2]);
    int j=2, aj=a[2];
    for (int jj=1;jj<=N;jj++){
      int val;
      if (jj==j) val = P[jj] - 2*aj*N - 2*aj*R[2*j] + 4;
      else { int kk = jj>j?jj-j:j-jj; int dk = -2*aj*(av(j+kk)+av(j-kk));
             val = P[jj] - 4*aj*C[kk] - 2*aj*R[j+jj] + 4*aj*a[jj] - 2*aj*dk; }
      printf("jj=%d newP=%d\n", jj, val);
    }
    a[2]=-aj; bruteAll();
    printf("after flip P1=%d P2=%d\n",P[1],P[2]);
    return 0;
}
