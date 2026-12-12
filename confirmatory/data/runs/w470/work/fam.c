#include <stdio.h>
#include <stdlib.h>
int a[400],N;
int main(int argc,char**argv){
  N=atoi(argv[1]);
  int m=N/2; srand(7);
  for(int t=0;t<3;t++){
    for(int i=1;i<=m;i++){int b=(rand()&1)?1:-1; a[i]=b; a[N+1-i]=(i%2)?-b:b;}
    int nz=0; for(int k=2;k<N;k+=2){int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; if(c) nz++;}
    printf("N=%d trial %d: nonzero even C = %d of %d\n",N,t,nz,(N-1)/2);
  }
  return 0;
}
