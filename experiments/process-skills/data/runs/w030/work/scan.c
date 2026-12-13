#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 40
static int n;
static int L[MAXN][MAXN], inv[MAXN][MAXN], pos[MAXN][MAXN];
static inline int pairt(int r1,int r2){ int c=0; for(int s=0;s<n;s++){ int t2=L[r2][inv[r1][s]]; if(t2>s && L[r2][inv[r1][t2]]==s) c++; } return c; }
static int total(){ int t=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++) t+=pairt(r1,r2); return t; }
static void buildinv(){ for(int r=0;r<n;r++)for(int s=0;s<n;s++) inv[r][s]=-1; for(int s=0;s<n;s++)for(int c=0;c<n;c++) pos[s][c]=-1;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){ inv[r][L[r][c]]=c; pos[L[r][c]][c]=r; } }
static inline void setcell(int r,int c,int v){ L[r][c]=v; inv[r][v]=c; pos[v][c]=r; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d",&n)!=1) return 1;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1) return 1; fclose(f);
  buildinv(); int base=total(); printf("base=%d\n",base);
  int hist[200]; for(int i=0;i<200;i++) hist[i]=0; int bestd=-9999;
  int vis[MAXN],cyc[MAXN];
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){ if(a==b) continue;
    memset(vis,0,sizeof(int)*n);
    for(int st=0;st<n;st++){ if(vis[st])continue; int len=0,r=st;
      do{ vis[r]=1; cyc[len++]=r; r=pos[b][inv[r][a]]; }while(r!=st&&len<n);
      if(len<3) continue;
      for(int i=0;i<len;i++){ int rr=cyc[i]; int ca=inv[rr][a],cb=inv[rr][b]; setcell(rr,ca,b); setcell(rr,cb,a);}
      int nv=total();
      for(int i=0;i<len;i++){ int rr=cyc[i]; int ca=inv[rr][a],cb=inv[rr][b]; setcell(rr,ca,b); setcell(rr,cb,a);}
      int d=nv-base; if(d>bestd) bestd=d;
      if(d+100>=0&&d+100<200) hist[d+100]++;
    }
  }
  printf("best delta=%d\n",bestd);
  int cnt=0; for(int i=0;i<200;i++) if(hist[i]){ printf("delta %d: %d\n",i-100,hist[i]); cnt++; if(cnt>15) break;}
  return 0;
}
