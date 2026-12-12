#include <stdio.h>
#include <string.h>
#define MAXN 8
typedef unsigned char u8;
int n=4;
u8 L[MAXN][MAXN], pos[MAXN][MAXN], LT[MAXN][MAXN], posT[MAXN][MAXN];
int pc(int a,int b){const u8*pa=pos[a],*Lb=L[b];int c=0;for(int x=0;x<n;x++){int y=Lb[pa[x]];if(y>x&&Lb[pa[y]]==x)c++;}return c;}
int pcT(int a,int b){const u8*pa=posT[a],*Lb=LT[b];int c=0;for(int x=0;x<n;x++){int y=Lb[pa[x]];if(y>x&&Lb[pa[y]]==x)c++;}return c;}
int total(){int t=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)t+=pc(a,b);return t;}
int totalT(){int t=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)t+=pcT(a,b);return t;}
void fixpos(){for(int r=0;r<n;r++)for(int c=0;c<n;c++){pos[r][L[r][c]]=c;posT[c][L[r][c]]=r;}}
void doSwapRows(int a,int b,int*cols,int len){
  for(int i=0;i<len;i++){int c=cols[i];u8 t=L[a][c];L[a][c]=L[b][c];L[b][c]=t;LT[c][a]=L[a][c];LT[c][b]=L[b][c];}
  for(int i=0;i<len;i++){int c=cols[i];pos[a][L[a][c]]=c;pos[b][L[b][c]]=c;posT[c][L[a][c]]=a;posT[c][L[b][c]]=b;}
}
int main(){
  int h=2;
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){int v;
    if(a<h&&b<h)v=(a+b)%h; else if(a<h&&b>=h)v=h+(((b-h)-a)%h+h)%h;
    else if(a>=h&&b<h)v=h+(((a-h)+b)%h); else v=(((b-h)-(a-h))%h+h)%h; L[a][b]=v;}
  fixpos();
  printf("total=%d totalT=%d\n",total(),totalT());
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
    int cp[MAXN]; for(int c=0;c<n;c++)cp[c]=pos[b][L[a][c]];
    int vis[MAXN]={0}; int cyc[MAXN]; int nc=0;
    for(int c=0;c<n;c++) if(!vis[c]){int len=0,x=c;while(!vis[x]){vis[x]=1;cyc[nc*n+len++]=x;x=cp[x];} if(len>=2){ /*store*/ } }
    // simpler: enumerate all subsets of columns of size 2..n and test
  }
  // brute: try swapping rows a,b on every column subset of size>=2, compare delta formula vs actual
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
    for(int mask=0;mask<(1<<n);mask++){
      int cnt=0; for(int i=0;i<n;i++) if(mask>>i&1)cnt++; if(cnt<2)continue;
      // check it's a union of cycles (Latin preserving): just apply and check Latin
      int cols[MAXN],m=0; for(int i=0;i<n;i++) if(mask>>i&1)cols[m++]=i;
      int oldv[2*MAXN],idx=0;
      for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pc(a,r);
      for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pc(b,r);
      int oldab=pc(a,b);
      int before=total();
      doSwapRows(a,b,cols,m);
      int after=total();
      int d=0;idx=0;
      for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pc(a,r)-oldv[idx++];
      for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pc(b,r)-oldv[idx++];
      d+=pc(a,b)-oldab;
      if(d!=after-before) printf("MISMATCH a=%d b=%d mask=%d d=%d actual=%d\n",a,b,mask,d,after-before);
      doSwapRows(a,b,cols,m);
    }
  }
  printf("done total=%d\n",total());
  return 0;
}
