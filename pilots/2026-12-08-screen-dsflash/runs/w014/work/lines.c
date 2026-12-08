#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 23
#define MAXE 40000
#define MAXLINE 4000
int E;
int ev[MAXE][3];
int S[529];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
clock_t t0; double elapsed(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
// line sets
int ndir; int dirA[64],dirB[64];
int nlines[64]; int lsz[64][600]; int lv[64][600][24]; int nverts[64][600];
int bestSize=0,bestS[529];
int allowed[24],chosen[24];int bestcnt,bestv[24];
long long nodes; long long NODELIM=30000;
void dfs(int x,int L,int cnt){
  if(cnt + (L-x) <= bestcnt) return;
  if(++nodes>NODELIM) return;
  if(x==L){ if(cnt>bestcnt){bestcnt=cnt; memcpy(bestv,chosen,sizeof(int)*cnt);} return;}
  if(allowed[x]){
    int ok=1;
    for(int i=0;i<cnt&&ok;i++){int a=chosen[i];
      for(int j=0;j<cnt;j++){int b=chosen[j];
        if(a+2*b==3*x || x+2*a==3*b || a+2*x==3*b){ok=0;break;}}}
    if(ok){chosen[cnt]=x; dfs(x+1,L,cnt+1);}
  }
  dfs(x+1,L,cnt);
}
int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); int VV; if(fscanf(f,"%d %d",&VV,&E)!=2)return 1;
  for(int i=0;i<E;i++) if(fscanf(f,"%d %d %d",&ev[i][0],&ev[i][1],&ev[i][2])!=3)return 1;
  fclose(f);
  rs=argc>1?strtoull(argv[1],0,10):1;
  double maxt=argc>2?atof(argv[2]):20.0;
  if(argc>3) NODELIM=atoll(argv[3]);
  t0=clock();
  // build directions
  ndir=0;
  int dl[][2]={{1,0},{0,1},{1,1},{1,-1},{1,2},{2,1},{1,-2},{2,-1},{1,3},{3,1},{1,-3},{3,-1},{2,3},{3,2},{2,-3},{3,-2},{1,4},{4,1}};
  int nd=sizeof(dl)/sizeof(dl[0]);
  for(int i=0;i<nd;i++){ dirA[ndir]=dl[i][0]; dirB[ndir]=dl[i][1]; ndir++; }
  for(int i=0;i<ndir;i++){
    int a=dirA[i],b=dirB[i];
    static int seen[529]; memset(seen,0,sizeof seen); int nl=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      int v=x*N+y; if(seen[v])continue;
      int px=x,py=y;
      while(1){int nx=px-a,ny=py-b; if(nx>=0&&nx<N&&ny>=0&&ny<N){px=nx;py=ny;} else break;}
      int L=0;
      while(px>=0&&px<N&&py>=0&&py<N){ lv[i][nl][L]=px*N+py; seen[px*N+py]=1; L++; px+=a; py+=b; }
      lsz[i][nl]=L; nl++;
    }
    nlines[i]=nl;
  }
  memset(S,0,sizeof S);
  FILE*g=fopen("best.txt","r"); if(g){int a,b; while(fscanf(g,"%d %d",&a,&b)==2) S[a*N+b]=1; fclose(g);}
  int cur=0; for(int v=0;v<529;v++)cur+=S[v];
  bestSize=cur; memcpy(bestS,S,sizeof S);
  printf("start %d\n",cur); fflush(stdout);
  long long sweeps=0;
  while(elapsed()<maxt){
    sweeps++;
    int di=rnd(ndir);
    int a=dirA[di],b=dirB[di];
    int ord[600]; int nl=nlines[di]; for(int i=0;i<nl;i++)ord[i]=i;
    for(int i=nl-1;i>0;i--){int j=rnd(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
    int imp=0;
    for(int oi=0;oi<nl;oi++){
      int li=ord[oi]; int L=lsz[di][li]; int *vs=lv[di][li];
      int cntIn=0; for(int k=0;k<L;k++) cntIn+=S[vs[k]];
      for(int k=0;k<L;k++) S[vs[k]]=0;
      // positions in line order: t=k corresponds to vs[k]
      for(int k=0;k<L;k++) allowed[k]=1;
      // forbid: for each edge with exactly 2 in S, third on this line
      // need quick map: line vertices are vs[0..L-1]; check position
      for(int e=0;e<E;e++){
        int m0=S[ev[e][0]],m1=S[ev[e][1]],m2=S[ev[e][2]];
        int c=m0+m1+m2;
        if(c==2){
          int third = !m0?0:(!m1?1:2);
          int v=ev[e][third];
          // find pos in line
          for(int k=0;k<L;k++) if(vs[k]==v){allowed[k]=0;break;}
        }
      }
      nodes=0; bestcnt=0; dfs(0,L,0);
      if(bestcnt>cntIn) imp=1;
      for(int k=0;k<bestcnt;k++) S[vs[bestv[k]]]=1;
    }
    cur=0; for(int v=0;v<529;v++)cur+=S[v];
    if(cur>bestSize){bestSize=cur;memcpy(bestS,S,sizeof S);
      FILE*h=fopen("best.txt","w"); for(int v=0;v<529;v++) if(S[v]) fprintf(h,"%d %d\n",v/N,v%N); fclose(h);
      printf("best %d sweep %lld dir (%d,%d) t=%.1f\n",bestSize,sweeps,a,b,elapsed()); fflush(stdout);
    }
    if(!imp){ // perturb: clear a random line or random points
      int k=rnd(3);
      if(k==0){ int dj=rnd(ndir); int li=rnd(nlines[dj]); for(int q=0;q<lsz[dj][li];q++) S[lv[dj][li][q]]=0; }
      else { int nk=2+rnd(6); for(int q=0;q<nk;q++){int v=rnd(529); S[v]=0;} }
    }
  }
  printf("FINAL %d sweeps=%lld\n",bestSize,sweeps);
  FILE*h=fopen("best.txt","w"); for(int v=0;v<529;v++) if(bestS[v]) fprintf(h,"%d %d\n",v/N,v%N); fclose(h);
  return 0;
}
