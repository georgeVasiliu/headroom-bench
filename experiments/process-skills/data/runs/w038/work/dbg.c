#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int Ld[N+1],off[N+1],Sarr[8000],Tarr[8000],cnt[N+1];
static int divs[N+1][32],ndiv[N+1];
static signed char x[N+1];
static long long fullE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
int main(){
  int tot=1;
  for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=tot;tot+=Ld[d]+1;}
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];c+=Ld[d]-i/d+1;}cnt[i]=c;}
  srand(7);
  for(int i=1;i<=N;i++)x[i]=(rand()&1)?1:-1;
  // build
  for(int d=1;d<=N;d++){int t=0,o=off[d];for(int m=1;m<=Ld[d];m++){t+=x[m*d];Sarr[o+m]=t;}t=0;for(int m=Ld[d];m>=1;m--){t+=Sarr[o+m];Tarr[o+m]=t;}}
  long long E=fullE();
  printf("E0=%lld\n",E);
  for(int it=0;it<50;it++){
    int i=1+rand()%N;
    long long P=0;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];P+=Tarr[off[d]+i/d];}
    long long dd=4LL*(cnt[i]-(long long)x[i]*P);
    // apply
    int v=x[i];
    for(int t=0;t<ndiv[i];t++){int d=divs[i][t],k=i/d,o=off[d],c=Ld[d]-k+1;
      for(int m=k;m<=Ld[d];m++)Sarr[o+m]-=2*v;
      for(int j=1;j<=k;j++)Tarr[o+j]-=2*v*c;}
    x[i]=-v;
    E+=dd;
    long long f=fullE();
    if(f!=E){printf("MISMATCH it=%d i=%d pred=%lld actual=%lld\n",it,i,E,f);return 1;}
  }
  printf("all ok E=%lld\n",E);
  return 0;
}
