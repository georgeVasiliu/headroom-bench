#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int n;
static int L[32][32];
static int c[32][32];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }
static int pc(int r1,int r2){
  int p[32]; int i;
  for(i=0;i<n;i++) p[L[r1][i]]=L[r2][i];
  int cnt=0;
  for(i=0;i<n;i++){int y=p[i]; if(y>i&&p[y]==i)cnt++;}
  return cnt;
}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
int main(int argc,char**argv){ setbuf(stdout,NULL);
  n=atoi(argv[1]); int iters=atoi(argv[2]); rs=strtoull(argv[3],0,10);
  int r,s,q;
  for(r=0;r<n;r++)for(s=0;s<n;s++)L[r][s]=(r+s)%n;
  for(r=0;r<n;r++)for(s=r+1;s<n;s++){int v=pc(r,s);c[r][s]=v;c[s][r]=v;}
  int cur=total(); printf("total %d\n",cur);
  int it;
  for(it=0;it<iters;it++){
    int r1=rnd()%n,r2=rnd()%n; if(r1==r2)continue;
    int k=1+rnd()%3; int cols[32],used[32]; memset(used,0,sizeof(used));
    for(q=0;q<k;q++){int col; do{col=rnd()%n;}while(used[col]); used[col]=1; cols[q]=col;}
    int old=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2) old+=c[r1][s]+c[r2][s];
    old+=c[r1][r2];
    for(q=0;q<k;q++){int col=cols[q]; int tmp=L[r1][col];L[r1][col]=L[r2][col];L[r2][col]=tmp;}
    int nw=0;
    for(s=0;s<n;s++) if(s!=r1&&s!=r2){int v=pc(r1,s);c[r1][s]=c[s][r1]=v;nw+=v;v=pc(r2,s);c[r2][s]=c[s][r2]=v;nw+=v;}
    {int v=pc(r1,r2);c[r1][r2]=c[r2][r1]=v;nw+=v;}
    cur+=nw-old;
    if(it%20000==0) printf("%d cur=%d total=%d\n",it,cur,total());
  }
  return 0;
}
