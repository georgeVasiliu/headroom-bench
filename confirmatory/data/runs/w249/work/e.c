#include <stdio.h>
#include <stdlib.h>
int n,best,leaves,L[8][8],rb[8],cb[8];
void go(int r,int c){
  int s,r1,r2,c1,c2,cnt;
  if(r==n){leaves++;cnt=0;
    for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++)for(c1=0;c1<n;c1++)for(c2=c1+1;c2<n;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])cnt++;
    if(cnt>best){best=cnt;printf("best %d\n",cnt);}return;}
  if(c==n){go(r+1,0);return;}
  for(s=0;s<n;s++){
    if(rb[r]>>s&1)continue;
    if(cb[c]>>s&1)continue;
    if(c==0&&r>0&&s<L[r-1][0])continue;
    rb[r]|=1<<s;cb[c]|=1<<s;L[r][c]=s;
    go(r,c+1);
    rb[r]&=~(1<<s);cb[c]&=~(1<<s);
  }
}
int main(int argc,char**argv){
  int i;n=atoi(argv[1]);best=0;leaves=0;
  for(i=0;i<n;i++){L[0][i]=i;rb[0]|=1<<i;cb[i]|=1<<i;}
  go(1,0);
  printf("n=%d best=%d leaves=%d\n",n,best,leaves);
  return 0;
}
