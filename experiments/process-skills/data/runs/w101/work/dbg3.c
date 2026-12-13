#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n=6;
static int L[32][32];
static int c[32][32];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }
static int pc(int r1,int r2){int p[32],i;for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];int cnt=0;for(i=0;i<n;i++){int y=p[i];if(y>i&&p[y]==i)cnt++;}return cnt;}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
int main(){
  setbuf(stdout,NULL);
  int r,s,q;
  for(r=0;r<n;r++)for(s=0;s<n;s++)L[r][s]=(r+s)%n;
  for(r=0;r<n;r++)for(s=r+1;s<n;s++){int v=pc(r,s);c[r][s]=v;c[s][r]=v;}
  for(int it=0;it<5;it++){
    int r1=rnd()%n,r2=rnd()%n; if(r1==r2){it--;continue;}
    int k=1+rnd()%3; int cols[32],used[32]; memset(used,0,sizeof(used));
    for(q=0;q<k;q++){int col; do{col=rnd()%n;}while(used[col]); used[col]=1; cols[q]=col;}
    int old=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s];
    old+=c[r1][r2];
    int tb=total();
    for(q=0;q<k;q++){int col=cols[q]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp;}
    int ta=total();
    int nw=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;nw+=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;nw+=v;}
    {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;nw+=v;}
    printf("r1=%d r2=%d k=%d cols:",r1,r2,k); for(q=0;q<k;q++)printf(" %d",cols[q]);
    printf(" | old=%d nw=%d tb=%d ta=%d\n",old,nw,tb,ta);
  }
  return 0;
}
