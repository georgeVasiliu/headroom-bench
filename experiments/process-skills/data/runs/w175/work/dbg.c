#include <stdio.h>
#include <stdlib.h>
#define N 178
int A[N],C[N];
int evalE(int*a){int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];E+=c*c;}return E;}
int main(){
  srand(1);
  for(int i=0;i<N;i++) A[i]=(rand()&1)?1:-1;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=A[i]*A[i+k];C[k]=c;}
  int E=evalE(A);
  for(int it=0;it<100000;it++){
    int j=1+rand()%(N-1);
    int aj=A[j], dE=0, d[N];
    int m = j < (N-1-j) ? j : (N-1-j);
    for(int k=1;k<=m;k++){int dk=-2*aj*(A[j-k]+A[j+k]); d[k]=dk; dE+=(2*C[k]+dk)*dk;}
    int kk;
    if(j<=N-1-j){ for(int k=j+1;k<N-j;k++){int dk=-2*aj*A[j+k]; d[k]=dk; dE+=(2*C[k]+dk)*dk;} kk=N-1-j; }
    else { for(int k=N-j;k<=j;k++){int dk=-2*aj*A[j-k]; d[k]=dk; dE+=(2*C[k]+dk)*dk;} kk=j; }
    for(int k=1;k<=kk;k++) C[k]+=d[k];
    A[j]=-aj;
    E+=dE;
    int E2=evalE(A);
    if(E!=E2){ printf("MISMATCH it=%d j=%d E=%d E2=%d\n",it,j,E,E2); return 1;}
  }
  printf("OK E=%d\n",E);
  return 0;
}
