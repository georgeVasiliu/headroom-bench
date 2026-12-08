#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 23
#define NV (N*N)
static int cmp3(const void*a,const void*b){const int*x=a,*y=b;for(int i=0;i<3;i++){if(x[i]!=y[i])return x[i]-y[i];}return 0;}
int main(){
  int (*t)[3]=malloc(sizeof(int)*3*200000);
  int nt=0;
  for(int x=0;x<N;x++)for(int y=0;y<N;y++){
    int R=x*N+y;
    for(int u=0;u<N;u++)for(int v=0;v<N;v++){
      if(u==x&&v==y)continue;
      int px=3*x-2*u,py=3*y-2*v;
      if(px<0||px>=N||py<0||py>=N)continue;
      int P=px*N+py,Q=u*N+v;
      int a[3]={P,Q,R};
      // sort
      for(int i=0;i<2;i++)for(int j=i+1;j<3;j++)if(a[j]<a[i]){int t2=a[i];a[i]=a[j];a[j]=t2;}
      t[nt][0]=a[0];t[nt][1]=a[1];t[nt][2]=a[2];nt++;
    }
  }
  qsort(t,nt,sizeof(int)*3,cmp3);
  int m=0;
  for(int i=0;i<nt;i++){ if(i>0&&cmp3(t[i],t[i-1])==0) continue; for(int k=0;k<3;k++)t[m][k]=t[i][k]; m++; }
  printf("%d\n",m);
  FILE*f=fopen("triples.txt","w");
  for(int i=0;i<m;i++)fprintf(f,"%d %d %d\n",t[i][0],t[i][1],t[i][2]);
  fclose(f);
  return 0;
}
