#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N];
static inline int AT(int ax,int a,int c){ return ax? L[c][a] : L[a][c]; }
static inline void SETAT(int ax,int a,int c,int v){ if(ax) L[c][a]=v; else L[a][c]=v; }
static int evalp(int ax,int r1,int r2){
  static int sig[N];
  for(int c=0;c<N;c++) sig[AT(ax,r1,c)]=AT(ax,r2,c);
  int cnt=0;
  for(int s=0;s<N;s++) if(sig[sig[s]]==s && sig[s]>s) cnt++;
  return cnt;
}
static int total(int ax){int tot=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)tot+=evalp(ax,a,b);return tot;}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
int main(int argc,char**argv){
  load(argv[1]);
  int cur=total(0);
  printf("cur=%d\n",cur);
  int bestd=-9999; 
  for(int ax=0;ax<2;ax++) for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){
    int sig[N],posx[N];
    for(int c=0;c<N;c++){sig[AT(ax,a,c)]=AT(ax,b,c);posx[AT(ax,a,c)]=c;}
    int seen[N]={0},cyc[N][N],ncyc=0,len[N];
    for(int s=0;s<N;s++) if(!seen[s]){int x=s,k=0;while(!seen[x]){seen[x]=1;cyc[ncyc][k++]=x;x=sig[x];}len[ncyc]=k;ncyc++;}
    /* enumerate all nonempty proper subsets of cycles if ncyc<=12, else subsets up to size3 */
    long long lim = (ncyc<=12)? (1LL<<ncyc) : 0;
    for(long long mask=1; mask<lim; mask++){
      int totlen=0; for(int q=0;q<ncyc;q++) if(mask>>q&1) totlen+=len[q];
      if(totlen==N) continue;
      /* apply */
      int cols[N],ns=0;
      for(int q=0;q<ncyc;q++) if(mask>>q&1) for(int k=0;k<len[q];k++) cols[ns++]=posx[cyc[q][k]];
      for(int i=0;i<ns;i++){int c=cols[i];int x=AT(ax,a,c),y=AT(ax,b,c);SETAT(ax,a,c,y);SETAT(ax,b,c,x);}
      int nt=0; for(int x=0;x<N;x++)for(int y=x+1;y<N;y++) nt+=evalp(ax,x,y);
      int d=nt-cur; if(d>bestd){bestd=d;printf("best delta %d ax=%d a=%d b=%d mask=%lld\n",d,ax,a,b,mask);}
      for(int i=0;i<ns;i++){int c=cols[i];int x=AT(ax,a,c),y=AT(ax,b,c);SETAT(ax,a,c,y);SETAT(ax,b,c,x);}
    }
  }
  printf("max delta=%d\n",bestd);
  return 0;
}
