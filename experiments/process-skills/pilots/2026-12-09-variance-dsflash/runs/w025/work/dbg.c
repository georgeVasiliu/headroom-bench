#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define ROWS 31
#define COLS 16
#define NT 560
static int M[ROWS][COLS];
static int cnt[NT][27];
static int tidx[COLS][COLS][COLS];
static unsigned long long st=88172645463325252ull;
static inline unsigned long long rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static int build(void){ memset(cnt,0,sizeof cnt); int s=0;
  for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++){ int t=tidx[i][j][l]; int seen=0;
    for(int r=0;r<ROWS;r++){ int p=9*M[r][i]+3*M[r][j]+M[r][l]; if(cnt[t][p]==0) seen++; cnt[t][p]++; } s+=seen; } return s; }
int main(){
  int t=0; for(int i=0;i<COLS;i++)for(int j=i+1;j<COLS;j++)for(int l=j+1;l<COLS;l++) tidx[i][j][l]=t++;
  for(int r=0;r<ROWS;r++)for(int c=0;c<COLS;c++) M[r][c]=rndint(3);
  int cur=build(); printf("start %d\n",cur);
  for(int it=0;it<20000;it++){
    int r=rndint(ROWS), c=rndint(COLS), nv=rndint(3);
    int ov=M[r][c]; if(nv==ov) continue;
    int n=0, delta=0; int ts[128],po[128],pn[128];
    for(int j=0;j<COLS;j++){ if(j==c) continue;
      for(int l=j+1;l<COLS;l++){ if(l==c) continue;
        int a,b,cc;
        if(c<j){a=c;b=j;cc=l;} else if(c<l){a=j;b=c;cc=l;} else {a=j;b=l;cc=c;}
        int old=9*M[r][a]+3*M[r][b]+M[r][cc];
        int w=(c==a)?9:((c==b)?3:1);
        int nw=old+(nv-ov)*w;
        int tt=tidx[a][b][cc];
        delta += (cnt[tt][nw]==0)-(cnt[tt][old]==1);
        ts[n]=tt;po[n]=old;pn[n]=nw;n++; } }
    if(n!=105){ printf("BAD n=%d\n",n); return 1; }
    for(int k=0;k<n;k++){ cnt[ts[k]][po[k]]--; cnt[ts[k]][pn[k]]++; }
    M[r][c]=nv; cur+=delta;
    int real=0; for(int tt=0;tt<NT;tt++)for(int p=0;p<27;p++) if(cnt[tt][p]>0) real++;
    int b2=build();
    if(real!=cur||b2!=cur){ printf("MISMATCH it=%d cur=%d real=%d build=%d\n",it,cur,real,b2); return 1; }
  }
  printf("ok\n"); return 0;
}
