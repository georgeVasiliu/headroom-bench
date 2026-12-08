#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 23
#define MAXE 40000
int E;
int ev[MAXE][3];
int S[N][N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
clock_t t0; double elapsed(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
int bestSize=0,bestS[N][N];
int allowed[23]; // allowed[x]
int chosen[23],nch; int bestv[23]; int bestcnt;
int Ad[23][23]; int Acnt[23]; // conflicts between chosen elements? simpler: list of triples in 1D
int trip[300][3],ntrip;
void dfs(int x,int cnt,int lastinc){
  if(cnt + (23-x) <= bestcnt) return;
  if(x==23){ if(cnt>bestcnt){bestcnt=cnt; memcpy(bestv,chosen,sizeof(bestv));} return;}
  // try include x
  if(allowed[x]){
    int ok=1;
    for(int i=0;i<cnt&&ok;i++){int a=chosen[i];
      for(int j=0;j<cnt;j++){int b=chosen[j];
        if(a+2*b==3*x || x+2*a==3*b || a+2*x==3*b){ok=0;break;} }
      }
    if(ok){chosen[cnt]=x; dfs(x+1,cnt+1,x);}
  }
  dfs(x+1,cnt,lastinc);
}
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); int VV; if(fscanf(f,"%d %d",&VV,&E)!=2)return 1;
  for(int i=0;i<E;i++) if(fscanf(f,"%d %d %d",&ev[i][0],&ev[i][1],&ev[i][2])!=3)return 1;
  fclose(f);
  rs=argc>1?strtoull(argv[1],0,10):1;
  double maxt=argc>2?atof(argv[2]):20.0;
  t0=clock();
  // init from best.txt if exists else empty/greedy
  memset(S,0,sizeof S);
  FILE*g=fopen("best.txt","r"); if(g){int a,b; while(fscanf(g,"%d %d",&a,&b)==2) S[a][b]=1; fclose(g);}
  // id map
  int id[N][N]; for(int x=0;x<N;x++)for(int y=0;y<N;y++) id[x][y]=x*N+y;
  int cur=0; for(int x=0;x<N;x++)for(int y=0;y<N;y++) cur+=S[x][y];
  bestSize=cur; memcpy(bestS,S,sizeof S);
  printf("start %d\n",cur);
  int verbose = argc>3?atoi(argv[3]):1;
  long long sweeps=0;
  while(elapsed()<maxt){
    sweeps++;
    int improved=0;
    int trans = (sweeps%2); // alternate row / column sweeps
    for(int pass=0;pass<2;pass++){
      int ord[N]; for(int i=0;i<N;i++)ord[i]=i;
      for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
      for(int oi=0;oi<N;oi++){
        int line=ord[oi];
        // clear the line
        int cntIn=0;
        for(int k=0;k<N;k++){ int v = trans? S[k][line] : S[line][k]; cntIn+=v; }
        if(trans) { for(int k=0;k<N;k++) S[k][line]=0; } else { for(int k=0;k<N;k++) S[line][k]=0; }
        // forbidden flags
        for(int k=0;k<N;k++) allowed[k]=1;
        for(int e=0;e<E;e++){
          int c=0,third=-1;
          for(int t=0;t<3;t++){
            int v=ev[e][t]; int x=v/N, y=v%N;
            int m = trans? S[x][y] : S[x][y]; // S already cleared line
            if(m) c++; else third=t;
          }
          if(c==2){
            int v=ev[e][third]; int x=v/N,y=v%N;
            int ly = trans? x : y;   // fixed coord of "line"
            int pos= trans? y : x;
            if(ly==line) allowed[pos]=0;
          }
        }
        // solve 1D
        bestcnt=0; dfs(0,0,0);
        if(bestcnt>cntIn) improved=1;
        if(trans){ for(int k=0;k<bestcnt;k++) S[bestv[k]][line]=1; }
        else { for(int k=0;k<bestcnt;k++) S[line][bestv[k]]=1; }
      }
    }
    cur=0; for(int x=0;x<N;x++)for(int y=0;y<N;y++) cur+=S[x][y];
    if(cur>bestSize){bestSize=cur;memcpy(bestS,S,sizeof S);
      FILE*h=fopen("best.txt","w"); for(int x=0;x<N;x++)for(int y=0;y<N;y++) if(S[x][y]) fprintf(h,"%d %d\n",x,y); fclose(h);
      if(verbose) printf("best %d sweep %lld t=%.1f\n",bestSize,sweeps,elapsed()); fflush(stdout);
    }
    if(!improved){
      // perturb: clear a few random lines and re-optimize in next sweeps
      int k=1+rnd(3);
      for(int i=0;i<k;i++){ int line=rnd(N); int tr=rnd(2);
        if(tr){for(int j=0;j<N;j++)S[j][line]=0;} else {for(int j=0;j<N;j++)S[line][j]=0;}
      }
    }
  }
  printf("FINAL %d sweeps=%lld\n",bestSize,sweeps);
  return 0;
}
