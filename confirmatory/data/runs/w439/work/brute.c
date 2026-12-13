#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef NN
#define NN 24
#endif
static int x[NN+1];
static int L[NN+1],off[NN+1],*S;
static int divs[NN+1][16],ndiv[NN+1];
static long long E,bestE;
static int bx[NN+1];
int main(int argc,char**argv){
  int tot=0;
  for(int d=1;d<=NN;d++){L[d]=NN/d;off[d]=tot;tot+=L[d];}
  S=malloc(sizeof(int)*tot);
  for(int k=1;k<=NN;k++){ndiv[k]=0;for(int d=1;d<=k;d++)if(k%d==0)divs[k][ndiv[k]++]=d;}
  for(int i=1;i<=NN;i++)x[i]=1;
  // compute E
  E=0;
  for(int d=1;d<=NN;d++){int t=0;for(int m=1;m<=L[d];m++){t+=x[m*d];S[off[d]+m-1]=t;E+=(long long)t*t;}}
  bestE=E;memcpy(bx,x,sizeof(x));
  long long total=1LL<<NN;
  for(long long g=1;g<total;g++){
    int k=__builtin_ctzll(g)+1;
    int delta=-2*x[k];
    for(int q=0;q<ndiv[k];q++){
      int d=divs[k][q],j=k/d,b=off[d];
      for(int m=j;m<=L[d];m++){int old=S[b+m-1];S[b+m-1]=old+delta;E+= (long long)(S[b+m-1]*S[b+m-1]-old*old);}
    }
    x[k]=-x[k];
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));}
  }
  printf("N=%d exact optimum=%lld  seq=",NN,bestE);
  for(int i=1;i<=NN;i++)putchar(bx[i]>0?'+':'-');
  printf("\n");
  FILE*f=fopen(argv[1],"w");for(int i=1;i<=NN;i++)fputc(bx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
