#include <stdio.h>
#include <stdlib.h>
#define N 20
int L[N][N], pos[N][N];
int paircount(int a,int b){int f[N],s,c=0;for(s=0;s<N;s++)f[s]=L[b][pos[a][s]];for(s=0;s<N;s++)if(f[s]!=s&&f[f[s]]==s)c++;return c>>1;}
void fixpos(){int r,c;for(r=0;r<N;r++)for(c=0;c<N;c++)pos[r][L[r][c]]=c;}
void dihedral(){int a,b,c,d;for(a=0;a<2;a++)for(b=0;b<10;b++)for(c=0;c<2;c++)for(d=0;d<10;d++){int e2=((a?-d:d)+b)%10;if(e2<0)e2+=10;L[a*10+b][c*10+d]=(a+c)%2*10+e2;}}
int main(){
  dihedral(); fixpos();
  int tot=0,a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)tot+=paircount(a,b);
  printf("total %d\n",tot);
  int hist[64]={0}; int mx=-99;
  int r1,r2,c1,c2;
  for(r1=0;r1<N;r1++)for(r2=r1+1;r2<N;r2++)for(c1=0;c1<N;c1++)for(c2=c1+1;c2<N;c2++){
    int oldsum=0,x,aff[64],nu=0;
    for(x=0;x<N;x++){if(x!=r1)aff[nu++]=(x<r1?x*N+r1:r1*N+x);}
    for(x=0;x<N;x++){if(x!=r2){int p=(x<r2?x*N+r2:r2*N+x);int j,dup=0;for(j=0;j<nu;j++)if(aff[j]==p){dup=1;break;}if(!dup)aff[nu++]=p;}}
    for(x=0;x<nu;x++)oldsum+=paircount(aff[x]/N,aff[x]%N);
    int t1=L[r1][c1],t2=L[r1][c2],t3=L[r2][c1],t4=L[r2][c2];
    L[r1][c1]=t2;L[r1][c2]=t1;L[r2][c1]=t4;L[r2][c2]=t3;
    pos[r1][t2]=c1;pos[r1][t1]=c2;pos[r2][t4]=c1;pos[r2][t3]=c2;
    int newsum=0;for(x=0;x<nu;x++)newsum+=paircount(aff[x]/N,aff[x]%N);
    int d=newsum-oldsum; if(d>mx)mx=d; if(d>=-5&&d<40)hist[d+5]++;
    L[r1][c1]=t1;L[r1][c2]=t2;L[r2][c1]=t3;L[r2][c2]=t4;
    pos[r1][t1]=c1;pos[r1][t2]=c2;pos[r2][t3]=c1;pos[r2][t4]=c2;
  }
  printf("max delta %d\n",mx);
  for(int i=0;i<40;i++)if(hist[i])printf("delta %d : %d\n",i-5,hist[i]);
  return 0;
}
