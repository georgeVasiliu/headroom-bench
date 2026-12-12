#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 24
static int n,L[MAXN][MAXN],pos[MAXN][MAXN],pc[MAXN][MAXN];
static unsigned rs;
static inline unsigned rnd(void){ rs=rs*1664525u+1013904223u; return rs>>8; }
static inline int paircount(int r1,int r2){ const int*A=L[r1];const int*P=pos[r2];int c2=0;
  for(int c=0;c<n;c++){int p=P[A[c]]; if(p>c&&P[A[p]]==c)c2++;} return c2;}
static inline int getpc(int a,int b){return a<b?pc[a][b]:pc[b][a];}
static void recompute_all(void){for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)pc[i][j]=paircount(i,j);}
static void setpos(void){for(int i=0;i<n;i++)for(int j=0;j<n;j++)pos[i][L[i][j]]=j;}
static void write_sol(const char*fn,int sc){char t[256];snprintf(t,sizeof t,"%s.t",fn);FILE*f=fopen(t,"w");
  if(!f)return; for(int i=0;i<n;i++){for(int j=0;j<n;j++){if(j)fputc(' ',f);fprintf(f,"%d",L[i][j]);}fputc('\n',f);} fclose(f);rename(t,fn);
  FILE*g=fopen("best_score.txt","w"); if(g){fprintf(g,"%d\n",sc);fclose(g);} }
int main(int argc,char**argv){
  n=atoi(argv[1]); rs=(unsigned)atoi(argv[2])*2654435761u+7u; int mode=atoi(argv[3]);
  double tlim=atof(argv[4]); int init=atoi(argv[5]); const char*out=argv[6];
  int LH=(argc>7)?atoi(argv[7]):5000;
  if(init==0){for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n;}
  else if(init==1){int m=n/2;for(int a=0;a<m;a++)for(int e=0;e<2;e++){int r=2*a+e;
      for(int b=0;b<m;b++)for(int d=0;d<2;d++){int c=2*b+d;int aa=(a+((e==0)?b:((m-b)%m)))%m;L[r][c]=2*aa+((e+d)&1);}}}
  else if(init==3){FILE*f=fopen(argv[8],"r");for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(fscanf(f,"%d",&L[i][j])!=1)exit(1);fclose(f);}
  else {for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n;}
  setpos(); recompute_all();
  if(init==2||init==0){ for(int it=0;it<300000;it++){ /* randomize by cycle switches */
      int c1=rnd()%n,c2=rnd()%n; if(c1==c2)continue;
      int nxt[MAXN],rowOf[MAXN],vis[MAXN]; memset(vis,0,sizeof vis);
      for(int r=0;r<n;r++){nxt[L[r][c1]]=L[r][c2];rowOf[L[r][c1]]=r;}
      for(int s=0;s<n;s++){ if(vis[s])continue; int cyc[MAXN],m=0,x=s;
        while(!vis[x]){vis[x]=1;cyc[m++]=x;x=nxt[x];}
        for(int i=0;i<m;i++){int r=rowOf[cyc[i]];int a=L[r][c1],b=L[r][c2];L[r][c1]=b;L[r][c2]=a;pos[r][b]=c1;pos[r][a]=c2;}}
    } recompute_all(); }
  int cur=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)cur+=pc[i][j];
  int best=cur; write_sol(out,best);
  static long hist[400000]; for(int i=0;i<LH;i++)hist[i]=cur; int idx=0;
  int newp[MAXN]; clock_t t0=clock(); long iters=0;
  while(1){ if(((iters&255)==0)){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break;} iters++;
    int c1=rnd()%n,c2=rnd()%n; if(c1==c2)continue;
    int nxt[MAXN],rowOf[MAXN],vis[MAXN],nrows=0,rows[MAXN];
    memset(vis,0,sizeof vis);
    for(int r=0;r<n;r++){nxt[L[r][c1]]=L[r][c2];rowOf[L[r][c1]]=r;}
    int okcyc=0;
    for(int s=0;s<n&&!okcyc;s++){ if(vis[s])continue; int cyc[MAXN],m=0,x=s;
      while(!vis[x]){vis[x]=1;cyc[m++]=x;x=nxt[x];}
      if(m>=3&&m<=12){ if((rnd()&1)||m<=4){ for(int i=0;i<m;i++)rows[nrows++]=rowOf[cyc[i]]; okcyc=1; } } }
    if(!okcyc)continue;
    long oldsum=0; for(int i=0;i<nrows;i++){int r=rows[i];for(int x=0;x<n;x++)if(x!=r)oldsum+=getpc(r,x);}
    /* also pairs among cycle rows counted twice: subtract duplicates */
    for(int i=0;i<nrows;i++)for(int j=i+1;j<nrows;j++)oldsum-=2*getpc(rows[i],rows[j]);
    for(int i=0;i<nrows;i++){int r=rows[i];int a=L[r][c1],b=L[r][c2];L[r][c1]=b;L[r][c2]=a;pos[r][b]=c1;pos[r][a]=c2;}
    long newsum=0; static int nv[MAXN][MAXN];
    for(int i=0;i<nrows;i++){int r=rows[i];for(int x=0;x<n;x++)if(x!=r){int v=paircount(r,x);nv[i][x]=v;newsum+=v;}}
    for(int i=0;i<nrows;i++)for(int j=i+1;j<nrows;j++)newsum-=2*nv[i][rows[j]];
    int delta=(int)(newsum-oldsum); int accept=0;
    if(mode==0){ double T=0.6; if(delta>=0)accept=1; else if((double)(rnd()%1000000)/1e6<exp(-delta/T))accept=1; }
    else { int cand=cur+delta; if(cand>=cur||cand>=hist[idx])accept=1; }
    if(accept){ for(int i=0;i<nrows;i++){int r=rows[i];for(int x=0;x<n;x++)if(x!=r){if(x<r)pc[x][r]=nv[i][x];else pc[r][x]=nv[i][x];}}
      cur+=delta; if(cur>best){best=cur;write_sol(out,best);} }
    else { for(int i=0;i<nrows;i++){int r=rows[i];int a=L[r][c1],b=L[r][c2];L[r][c1]=b;L[r][c2]=a;pos[r][b]=c1;pos[r][a]=c2;} }
    if(mode==1){ if(cur>hist[idx])hist[idx]=cur; idx++; if(idx>=LH)idx=0; }
  }
  printf("n=%d init=%d mode=%d best=%d iters=%ld\n",n,init,mode,best,iters); return 0;
}
