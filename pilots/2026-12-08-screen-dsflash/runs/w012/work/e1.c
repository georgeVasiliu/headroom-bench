#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int q=37,n;
static int perm[64];
int score(int *pp,int m){
  static char seen[64][130];
  memset(seen,0,sizeof(seen));
  int c=0;
  for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
    int di=j-i, dj=pp[j]-pp[i]+64;
    if(!seen[di][dj]){seen[di][dj]=1;c++;}
  }
  return c;
}
int main(){
  int prim[64],np=0;
  for(int g=2;g<q;g++){
    int x=1,ok=1;
    for(int k=1;k<q-1;k++){x=x*g%q; if(x==1&&k<q-1){ok=0;break;}}
    if(ok) prim[np++]=g;
  }
  printf("primitive roots of 37: ");for(int i=0;i<np;i++)printf("%d ",prim[i]);printf("\n");
  int best=0;int bestperm[64],bg=0,bs[3];
  for(int t=0;t<np;t++){
    int g=prim[t];
    int a[40]; int x=1;
    for(int i=0;i<q-1;i++){x=x*g%q;a[i]=x;} // a[i]=g^{i+1} mod q, values 1..36
    for(int d1=0;d1<36;d1++)for(int d2=d1+1;d2<36;d2++)for(int d3=d2+1;d3<36;d3++){
      int vals[40],m=0;
      for(int i=0;i<36;i++){if(i==d1||i==d2||i==d3)continue;vals[m++]=a[i];}
      // compress values (all distinct)
      int pp[40];
      for(int i=0;i<m;i++){int r=1;for(int j=0;j<m;j++)if(vals[j]<vals[i])r++;pp[i]=r;}
      int s=score(pp,m);
      if(s>best){best=s;bg=g;bs[0]=d1;bs[1]=d2;bs[2]=d3;memcpy(bestperm,pp,sizeof(pp));printf("best %d g=%d del=%d,%d,%d\n",s,g,d1,d2,d3);}
    }
  }
  printf("FINAL best %d g=%d\n",best,bg);
  for(int i=0;i<33;i++)printf("%d ",bestperm[i]);printf("\n");
  return 0;
}
