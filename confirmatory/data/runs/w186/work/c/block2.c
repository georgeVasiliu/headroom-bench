#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N];
static int countI(void){
  int tot=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    int pos[N],perm[N];
    for(int c=0;c<N;c++)pos[L[i][c]]=c;
    for(int a=0;a<N;a++)perm[a]=L[j][pos[a]];
    int cnt=0;
    for(int a=0;a<N;a++)if(perm[a]!=a&&perm[perm[a]]==a)cnt++;
    tot+=cnt/2;
  }
  return tot;
}
static int valid(void){
  for(int i=0;i<N;i++){int s=0;for(int c=0;c<N;c++)s|=1<<L[i][c];if(s!=((1<<N)-1))return 0;}
  for(int c=0;c<N;c++){int s=0;for(int r=0;r<N;r++)s|=1<<L[r][c];if(s!=((1<<N)-1))return 0;}
  return 1;
}
static int gm(int x,int y);
static int ginv(int x);
static int G;
static int dmul(int x,int y){
  int a=x%5,e=x/5,b=y%5,d=y/5;
  int bb=(e==0)?b:((5-b)%5);
  return (a+bb)%5+5*((e+d)&1);
}
static int dinv(int x){int a=x%5,e=x/5;return e==0?((5-a)%5):(a+5);}
static int zmul(int x,int y){return (x+y)%10;}
static int zinv(int x){return (10-x)%10;}
static int mul(int x,int y){return G==0?zmul(x,y):dmul(x,y);}
static int inv(int x){return G==0?zinv(x):dinv(x);}
int main(int argc,char**argv){
  G=argc>1?atoi(argv[1]):1;
  for(int i=0;i<10;i++)for(int e=0;e<2;e++)for(int j=0;j<10;j++)for(int d=0;d<2;d++){
    int g;
    if(e==0){ g = (d==0)? mul(inv(i),j) : mul(i,j); }
    else { g = (d==0)? mul(j,i) : mul(j,inv(i)); }
    L[2*i+e][2*j+d]=2*g+(e^d);
  }
  printf("G=%d valid %d total %d\n",G,valid(),countI());
  char p[64]; sprintf(p,"/work/b%d.txt",G);
  FILE*f=fopen(p,"w");
  for(int i=0;i<N;i++){for(int c=0;c<N;c++){if(c)fprintf(f," ");fprintf(f,"%d",L[i][c]);}fprintf(f,"\n");}
  fclose(f);
  return 0;
}
