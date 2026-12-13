#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
typedef struct { int a[N][N]; } LS;
static int pos[N];
static int pairscore(LS*L,int r,int r2){
  int t=0;
  for(int c=0;c<N;c++) pos[L->a[r][c]]=c;
  for(int c=0;c<N;c++){int x=L->a[r][c], y=L->a[r2][c]; if(L->a[r2][pos[y]]==x && pos[y]>c) t++;}
  return t;
}
static void readLS(LS*L,const char*fn){FILE*f=fopen(fn,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L->a[r][c])!=1)exit(1);fclose(f);}
int main(){
  LS L; readLS(&L,"d20.txt");
  int tot=0; for(int r=0;r<N;r++)for(int r2=r+1;r2<N;r2++) tot+=pairscore(&L,r,r2);
  printf("score %d\n",tot);
  int r1=0,r2=1; int p[N],seen[N];
  for(int c=0;c<N;c++) pos[L.a[r1][c]]=c;
  for(int c=0;c<N;c++) p[c]=pos[L.a[r2][c]];
  printf("p:"); for(int c=0;c<N;c++) printf(" %d",p[c]); printf("\n");
  memset(seen,0,sizeof(seen));
  for(int c=0;c<N;c++) if(!seen[c]){int k=0,u=c;while(!seen[u]){seen[u]=1;k++;u=p[u];}printf("cycle len %d from %d\n",k,c);}
  return 0;
}
