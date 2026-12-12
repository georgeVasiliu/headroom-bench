#include <stdio.h>
#include <stdlib.h>
#define N 650
static int Ld[N+1],off[N+1],Sarr[8000],Tarr[8000];
static signed char x[N+1];
int main(){
  int tot=1;
  for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=tot;tot+=Ld[d]+1;}
  srand(7);
  for(int i=1;i<=N;i++)x[i]=(rand()&1)?1:-1;
  for(int d=1;d<=N;d++){int t=0,o=off[d];for(int m=1;m<=Ld[d];m++){t+=x[m*d];Sarr[o+m]=t;}t=0;for(int m=Ld[d];m>=1;m--){t+=Sarr[o+m];Tarr[o+m]=t;}}
  int i=113,v=x[i],k=i,d=1,o=off[1],c=Ld[1]-k+1;
  for(int m=k;m<=Ld[d];m++)Sarr[o+m]-=2*v;
  for(int j=1;j<=k;j++)Tarr[o+j]-=2*v*c;
  x[i]=-v;
  int t=0;for(int m=1;m<=Ld[1];m++){t+=x[m];if(Sarr[o+m]!=t){printf("S mismatch at %d\n",m);break;}}
  t=0;for(int m=Ld[1];m>=1;m--){t+=Sarr[o+m];if(Tarr[o+m]!=t){printf("T mismatch at m=%d got %d want %d\n",m,Tarr[o+m],t);break;}}
  return 0;
}
