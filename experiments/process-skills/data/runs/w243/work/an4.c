#include <stdio.h>
#include <stdlib.h>
int N; int L[32][32];
int comp(int*a,int*b,int*c,int n){for(int i=0;i<n;i++)c[i]=b[a[i]];return 0;}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); N=atoi(argv[2]);
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1)return 1;
  int inv[32][32]; for(int r=0;r<N;r++)for(int c=0;c<N;c++)inv[r][L[r][c]]=c;
  int sig[32][32];
  // sig'[r] = sigma_0^{-1} sigma_r : sig'[r][c] = inv[0][L[r][c]]
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)sig[r][c]=inv[0][L[r][c]];
  // class of row 0 = {0,2,5}
  int cls[32]; for(int i=0;i<N;i++)cls[i]=0;
  int c0[3]={0,2,5};
  int outside[32],no=0;
  for(int r=0;r<N;r++){int in=0;for(int k=0;k<3;k++)if(r==c0[k])in=1; if(!in)outside[no++]=r;}
  printf("outside %d:",no); for(int i=0;i<no;i++)printf(" %d",outside[i]); printf("\n");
  // check involutions & commutativity
  int okinv=1,okcomm=1;
  for(int i=0;i<no;i++){int r=outside[i]; int t[32]; comp(sig[r],sig[r],t,N); for(int c=0;c<N;c++)if(t[c]!=c)okinv=0;}
  for(int i=0;i<no;i++)for(int j=i+1;j<no;j++){
    int a[32],b[32]; comp(sig[outside[i]],sig[outside[j]],a,N); comp(sig[outside[j]],sig[outside[i]],b,N);
    for(int c=0;c<N;c++)if(a[c]!=b[c])okcomm=0;
  }
  printf("all involutions %d, all commute %d\n",okinv,okcomm);
  return 0;
}
