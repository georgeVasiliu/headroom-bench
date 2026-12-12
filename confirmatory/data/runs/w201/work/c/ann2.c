#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int L[N][N];
static int tm[N][N];
static int cur;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static int evalp(int r1,int r2){
  static int sig[N];
  for(int c=0;c<N;c++) sig[L[r1][c]]=L[r2][c];
  int cnt=0;
  for(int s=0;s<N;s++) if(sig[sig[s]]==s && sig[s]>s) cnt++;
  return cnt;
}
static int valid(void){
  for(int i=0;i<N;i++){int m[N]={0};for(int j=0;j<N;j++){if(m[L[i][j]]++)return 0;}}
  for(int j=0;j<N;j++){int m[N]={0};for(int i=0;i<N;i++){if(m[L[i][j]]++)return 0;}}
  return 1;
}
static int total(void){
  int tot=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){tm[a][b]=evalp(a,b);tot+=tm[a][b];}
  return tot;
}
static void save(const char*path,int tot){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j==N-1?"%d\n":"%d ",L[i][j]);}
  fclose(f);
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
int main(int argc,char**argv){
  const char* start=argv[1]; const char* out=argv[2];
  long long iters=atoll(argv[3]); rs=strtoull(argv[4],0,10); double t0=atof(argv[5]); double t1=atof(argv[6]);
  load(start); cur=total();
  if(!valid()){fprintf(stderr,"invalid start\n");return 1;}
  int best=cur; save(out,cur);
  int colsel[N],ns;
  for(long long it=0; it<iters; it++){
    double T = t0*pow(t1/t0,(double)it/(double)iters);
    int a=rndi(N), b=rndi(N); while(b==a) b=rndi(N);
    if(rnd()%2){int t=a;a=b;b=t;} // order matters little
    // build sigma: sig[x]=y meaning L[a][c]=x -> L[b][c]=y
    static int sig[N], posx[N], posy[N];
    for(int c=0;c<N;c++){ sig[L[a][c]]=L[b][c]; posx[L[a][c]]=c; posy[L[b][c]]=c; }
    // pick a random cycle
    int seen[N]={0}; int cyc[N][N],ncyc=0,len[N];
    for(int s=0;s<N;s++) if(!seen[s]){ int x=s,k=0; while(!seen[x]){seen[x]=1;cyc[ncyc][k++]=x;x=sig[x];} len[ncyc]=k;ncyc++; }
    // choose union of cycles: pick a random cycle, and with prob add more
    int pick=rndi(ncyc);
    int use[N]={0}; use[pick]=1;
    int extra=rndi(4); // 0..3 extra cycles
    for(int e=0;e<extra;e++){ int q=rndi(ncyc); use[q]=1; }
    ns=0; int totlen=0;
    for(int q=0;q<ncyc;q++) if(use[q]) { totlen+=len[q]; }
    if(totlen==N) continue; // all columns -> pure row swap, no change
    for(int q=0;q<ncyc;q++) if(use[q]) for(int k=0;k<len[q];k++){ colsel[ns++]=posx[cyc[q][k]]; }
    // swap
    for(int i=0;i<ns;i++){int c=colsel[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp;}
    int nt=cur;
    for(int x=0;x<N;x++){ if(x==a||x==b) continue;
      int o1=(x<a)?tm[x][a]:tm[a][x];
      int o2=(x<b)?tm[x][b]:tm[b][x];
      nt += evalp(a,x)+evalp(b,x)-o1-o2;
    }
    int oab=tm[a<b?a:b][a<b?b:a];
    int nab=evalp(a,b);
    nt += nab-oab;
    int delta=nt-cur;
    int accept = (delta>=0) || (rnd()%1000000 < (unsigned)(1000000.0*exp(delta/T)));
    if(accept){
      cur=nt;
      for(int x=0;x<N;x++){ if(x==a||x==b) continue;
        int n1=evalp(a,x), n2=evalp(b,x);
        if(x<a)tm[x][a]=n1; else tm[a][x]=n1;
        if(x<b)tm[x][b]=n2; else tm[b][x]=n2;
      }
      if(a<b)tm[a][b]=nab; else tm[b][a]=nab;
      if(cur>best){best=cur; save(out,best);}
    } else {
      for(int i=0;i<ns;i++){int c=colsel[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp;}
    }
  }
  fprintf(stderr,"FINAL cur=%d best=%d valid=%d\n",cur,best,valid());
  return 0;
}
