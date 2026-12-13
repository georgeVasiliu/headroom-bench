#include <stdio.h>
int n,L[8][8],best=0;long leaves=0;
int sc(void){int c=0,r1,r2,c1,c2;for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++)for(c1=0;c1<n;c1++)for(c2=c1+1;c2<n;c2++)if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])c++;return c;}
void go(int r,int c,int*rb,int*cb){if(r==n){leaves++;int s=sc();if(s>best){best=s;printf("best %d\n",s);fflush(stdout);}return;}
 if(c==n){go(r+1,0,rb,cb);return;}
 int s;if(r==1&&c==0)printf("at 1,0 n=%d L00=%d\n",n,L[0][0]);for(s=0;s<n;s++)if(!(rb[r]>>s&1)&&!(cb[c]>>s&1)&&(c>0||s>L[r-1][0])){rb[r]|=1<<s;cb[c]|=1<<s;L[r][c]=s;go(r,c+1,rb,cb);rb[r]&=~(1<<s);cb[c]&=~(1<<s);} }
int main(int argc,char**argv){n=atoi(argv[1]);int rb[8]={0},cb[8]={0};for(int i=0;i<n;i++){L[0][i]=i;rb[0]|=1<<i;cb[i]|=1;}
 go(1,0,rb,cb);printf("n=%d best=%d leaves=%ld\n",n,best,leaves);}
