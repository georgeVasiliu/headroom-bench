#include <stdio.h>
#include <string.h>
static int n=10;
static int L[32][32];
static int c[32][32];
static int pc(int r1,int r2){int p[32],i;for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];int cnt=0;for(i=0;i<n;i++){int y=p[i];if(y>i&&p[y]==i)cnt++;}return cnt;}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
int main(){
  int m=n/2,r,s,i;
  for(r=0;r<n;r++)for(s=0;s<n;s++){int ii=r/2,b=r%2,jj=s/2,cc=s%2;int k=((ii+(cc?-jj:jj))%m+m)%m;L[r][s]=k*2+((b+cc)%2);}
  for(r=0;r<n;r++)for(s=r+1;s<n;s++){int v=pc(r,s);c[r][s]=c[s][r]=v;}
  int r1=0,r2=3;
  int old=0;
  for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s];
  old+=c[r1][r2];
  printf("old=%d total=%d sum_all_c=%d\n",old,total(),({int t=0;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=c[r][s];t;}));
  int rows[4]={8,7,2,1};
  for(i=0;i<4;i++){int rr=rows[i];int tmp=L[rr][r1];L[rr][r1]=L[rr][r2];L[rr][r2]=tmp;}
  int nw=0;
  for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(s,r1);nw+=v;v=pc(s,r2);nw+=v;}
  nw+=pc(r1,r2);
  printf("nw=%d total_after=%d\n",nw,total());
  return 0;
}
