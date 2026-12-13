#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N;
#define MAXN 20
static int L[MAXN][MAXN];
static int tm[MAXN][MAXN];
static int cur;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static inline int AT(int ax,int a,int c){ return ax? L[c][a] : L[a][c]; }
static inline void SETAT(int ax,int a,int c,int v){ if(ax) L[c][a]=v; else L[a][c]=v; }
static int evalp(int ax,int r1,int r2){
  static int sig[MAXN];
  for(int c=0;c<N;c++) sig[AT(ax,r1,c)]=AT(ax,r2,c);
  int cnt=0;
  for(int s=0;s<N;s++) if(sig[sig[s]]==s && sig[s]>s) cnt++;
  return cnt;
}
static int valid(void){
  for(int i=0;i<N;i++){int m[MAXN]={0};for(int j=0;j<N;j++){if(m[L[i][j]]++)return 0;}}
  for(int j=0;j<N;j++){int m[MAXN]={0};for(int i=0;i<N;i++){if(m[L[i][j]]++)return 0;}}
  return 1;
}
static int total(void){
  int tot=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){tm[a][b]=evalp(0,a,b);tot+=tm[a][b];}
  return tot;
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j==N-1?"%d\n":"%d ",L[i][j]);}
  fclose(f);
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int i=0,j=0,v;
  while(fscanf(f,"%d",&v)==1){ L[i][j]=v; if(++j==N){j=0;i++;} }
  fclose(f); return i==N;
}
/* try one random move; returns delta, applies if applied */
static int trymove(int applyIfBetter,int *applied){
  int ax = (rnd()&1);
  int a=rndi(N), b=rndi(N); while(b==a) b=rndi(N);
  static int sig[MAXN], posx[MAXN];
  for(int c=0;c<N;c++){ sig[AT(ax,a,c)]=AT(ax,b,c); posx[AT(ax,a,c)]=c; }
  int seen[MAXN]={0}; int cyc[MAXN][MAXN],ncyc=0,len[MAXN];
  for(int s=0;s<N;s++) if(!seen[s]){ int x=s,k=0; while(!seen[x]){seen[x]=1;cyc[ncyc][k++]=x;x=sig[x];} len[ncyc]=k;ncyc++; }
  int use[MAXN]={0}; use[rndi(ncyc)]=1;
  int extra=rndi(4);
  for(int e=0;e<extra;e++) use[rndi(ncyc)]=1;
  int cols[MAXN],ns=0,totlen=0;
  for(int q=0;q<ncyc;q++) if(use[q]) totlen+=len[q];
  if(totlen==N) return 0;
  for(int q=0;q<ncyc;q++) if(use[q]) for(int k=0;k<len[q];k++) cols[ns++]=posx[cyc[q][k]];
  for(int i=0;i<ns;i++){int c=cols[i]; int x=AT(ax,a,c), y=AT(ax,b,c); SETAT(ax,a,c,y); SETAT(ax,b,c,x);}
  int nt=cur;
  for(int x=0;x<N;x++){ if(x==a||x==b) continue;
    int o1=(x<a)?tm[x][a]:tm[a][x];
    int o2=(x<b)?tm[x][b]:tm[b][x];
    nt += evalp(ax,a,x)+evalp(ax,b,x)-o1-o2;
  }
  int oab=tm[a<b?a:b][a<b?b:a];
  int nab=evalp(ax,a,b);
  nt += nab-oab;
  int delta=nt-cur;
  *applied=1;
  cur=nt;
  for(int x=0;x<N;x++){ if(x==a||x==b) continue;
    int n1=evalp(ax,a,x), n2=evalp(ax,b,x);
    if(x<a)tm[x][a]=n1; else tm[a][x]=n1;
    if(x<b)tm[x][b]=n2; else tm[b][x]=n2;
  }
  if(a<b)tm[a][b]=nab; else tm[b][a]=nab;
  return delta;
}
static void undo_last_is_not_tracked(void){}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  const char* start=argv[2]; const char* out=argv[3];
  long long iters=atoll(argv[4]); rs=strtoull(argv[5],0,10); double t0=atof(argv[6]); double t1=atof(argv[7]);
  if(!load(start)){fprintf(stderr,"load fail\n");return 1;}
  cur=total();
  if(!valid()){fprintf(stderr,"invalid\n");return 1;}
  int best=cur; save(out);
  for(long long it=0; it<iters; it++){
    double T = t0*pow(t1/t0,(double)it/(double)iters);
    /* snapshot for reject */
    static int snap[MAXN][MAXN],snaptm[MAXN][MAXN]; int snapcur;
    int ax = (rnd()&1);
    int a=rndi(N), b=rndi(N); while(b==a) b=rndi(N);
    static int sig[MAXN], posx[MAXN];
    for(int c=0;c<N;c++){ sig[AT(ax,a,c)]=AT(ax,b,c); posx[AT(ax,a,c)]=c; }
    int seen[MAXN]={0}; int cyc[MAXN][MAXN],ncyc=0,len[MAXN];
    for(int s=0;s<N;s++) if(!seen[s]){ int x=s,k=0; while(!seen[x]){seen[x]=1;cyc[ncyc][k++]=x;x=sig[x];} len[ncyc]=k;ncyc++; }
    int use[MAXN]={0}; use[rndi(ncyc)]=1;
    int extra=rndi(4);
    for(int e=0;e<extra;e++) use[rndi(ncyc)]=1;
    int cols[MAXN],ns=0,totlen=0;
    for(int q=0;q<ncyc;q++) if(use[q]) totlen+=len[q];
    if(totlen==N) continue;
    for(int q=0;q<ncyc;q++) if(use[q]) for(int k=0;k<len[q];k++) cols[ns++]=posx[cyc[q][k]];
    for(int i=0;i<ns;i++){int c=cols[i]; int x=AT(ax,a,c), y=AT(ax,b,c); SETAT(ax,a,c,y); SETAT(ax,b,c,x);}
    int nt=cur;
    for(int x=0;x<N;x++){ if(x==a||x==b) continue;
      int o1=(x<a)?tm[x][a]:tm[a][x];
      int o2=(x<b)?tm[x][b]:tm[b][x];
      nt += evalp(ax,a,x)+evalp(ax,b,x)-o1-o2;
    }
    int oab=tm[a<b?a:b][a<b?b:a];
    int nab=evalp(ax,a,b);
    nt += nab-oab;
    int delta=nt-cur;
    int accept = (delta>=0) || (rnd()%1000000 < (unsigned)(1000000.0*exp(delta/T)));
    if(accept){
      cur=nt;
      for(int x=0;x<N;x++){ if(x==a||x==b) continue;
        int n1=evalp(ax,a,x), n2=evalp(ax,b,x);
        if(x<a)tm[x][a]=n1; else tm[a][x]=n1;
        if(x<b)tm[x][b]=n2; else tm[b][x]=n2;
      }
      if(a<b)tm[a][b]=nab; else tm[b][a]=nab;
      if(cur>best){best=cur; save(out);}
    } else {
      for(int i=0;i<ns;i++){int c=cols[i]; int x=AT(ax,a,c), y=AT(ax,b,c); SETAT(ax,a,c,y); SETAT(ax,b,c,x);}
    }
  }
  fprintf(stderr,"FINAL cur=%d best=%d valid=%d\n",cur,best,valid());
  return 0;
}
