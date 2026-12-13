#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXR 20000
#define MAXN (NC+1+MAXR*7)

static int U[MAXN],D[MAXN],L[MAXN],R[MAXN],S[NC+1],COL[MAXN],ROW[MAXN];
static int nrows=0;
static int rc[MAXR][7];
static int stackr[400]; static int sp=0;
static int holes,deadcount;
static int H;
static long nodes;
static double tlimit; static struct timespec t0;
static int bestcount=-1;
static int orients[8][7][2]; static int nor=0;

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t0.tv_sec)+(t.tv_nsec-t0.tv_nsec)*1e-9; }

static unsigned long rngstate=12345;
static unsigned long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

static int normadd(int cells[7][2]){
  int mx=1e9,my=1e9,i;
  for(i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  for(i=0;i<7;i++){ cells[i][0]-=mx; cells[i][1]-=my; }
  /* sort */
  for(i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(cells[j][0]<cells[i][0]||(cells[j][0]==cells[i][0]&&cells[j][1]<cells[i][1])){
      int a=cells[i][0],b=cells[i][1]; cells[i][0]=cells[j][0]; cells[i][1]=cells[j][1];
      cells[j][0]=a; cells[j][1]=b; }
  return 0;
}
static void buildorients(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],tmp[7][2],i;
  for(i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    /* rotate */
    for(i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    int a[7][2]; for(i=0;i<7;i++){a[i][0]=cur[i][0];a[i][1]=cur[i][1];}
    normadd(a);
    int dup=0; for(int k=0;k<nor;k++){int same=1;for(i=0;i<7;i++)if(orients[k][i][0]!=a[i][0]||orients[k][i][1]!=a[i][1]){same=0;break;} if(same){dup=1;break;}}
    if(!dup){ for(i=0;i<7;i++){orients[nor][i][0]=a[i][0];orients[nor][i][1]=a[i][1];} nor++; }
    for(i=0;i<7;i++){ tmp[i][0]=-cur[i][0]; tmp[i][1]=cur[i][1]; }
    for(i=0;i<7;i++){a[i][0]=tmp[i][0];a[i][1]=tmp[i][1];}
    normadd(a);
    dup=0; for(int k=0;k<nor;k++){int same=1;for(i=0;i<7;i++)if(orients[k][i][0]!=a[i][0]||orients[k][i][1]!=a[i][1]){same=0;break;} if(same){dup=1;break;}}
    if(!dup){ for(i=0;i<7;i++){orients[nor][i][0]=a[i][0];orients[nor][i][1]=a[i][1];} nor++; }
  }
}

/* hash set for dedupe of placements */
#define HS (1<<16)
static int hhead[HS]; static int hnext[MAXR]; static int hkey[MAXR];

static unsigned hashcells(int *c7){
  unsigned long h=1469598103u;
  for(int i=0;i<7;i++){ h^=(unsigned)c7[i]; h*=16777619u; }
  return (unsigned)(h&(HS-1));
}

static void addrow(int *c7){
  int h=hashcells(c7);
  for(int p=hhead[h];p!=-1;p=hnext[p]){
    if(memcmp(rc[p],c7,7*sizeof(int))==0) return;
  }
  memcpy(rc[nrows],c7,7*sizeof(int));
  hnext[nrows]=hhead[h]; hkey[nrows]=h; hhead[h]=nrows; nrows++;
}

static void buildplacements(void){
  for(int i=0;i<HS;i++) hhead[i]=-1;
  int tmp[7];
  for(int o=0;o<nor;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(orients[o][i][0]+1>w)w=orients[o][i][0]+1; if(orients[o][i][1]+1>h)h=orients[o][i][1]+1; }
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
      for(int i=0;i<7;i++) tmp[i]=(orients[o][i][0]+dx)*N+(orients[o][i][1]+dy);
      /* sort 7 */
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j]<tmp[i]){int t=tmp[i];tmp[i]=tmp[j];tmp[j]=t;}
      addrow(tmp);
    }
  }
}

static int nodecount=0;
static void initdlx(void){
  nodecount=NC+1;
  L[0]=NC;R[0]=1;
  for(int j=1;j<=NC;j++){ U[j]=D[j]=j; L[j]=j-1; R[j]=j+1; S[j]=0; }
  R[NC]=0;
  for(int i=0;i<nrows;i++){
    int first=nodecount;
    for(int k=0;k<7;k++){
      int nd=nodecount++; int c=rc[i][k]+1;
      COL[nd]=c; ROW[nd]=i;
      /* insert into column c bottom */
      U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd; S[c]++;
      if(k==0){ L[nd]=nd; R[nd]=nd; }
      else { int pr=nd-1; L[nd]=pr; R[nd]=R[pr]; L[R[pr]]=nd; R[pr]=nd; }
    }
    (void)first;
  }
}

static void cover(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c];
  if(S[c]==0) deadcount--;
  for(int i=D[c];i!=c;i=D[i])
    for(int j=R[i];j!=i;j=R[j]){
      if(--S[COL[j]]==0) deadcount++;
      U[D[j]]=U[j]; D[U[j]]=D[j];
    }
}
static void uncover(int c){
  for(int i=U[c];i!=c;i=U[i])
    for(int j=L[i];j!=i;j=L[j]){
      if(S[COL[j]]++==0) deadcount--;
      U[D[j]]=j; D[U[j]]=j;
    }
  L[R[c]]=c; R[L[c]]=c;
  if(S[c]==0) deadcount++;
}
static void skipcol(int c){ L[R[c]]=L[c]; R[L[c]]=R[c]; if(S[c]==0) deadcount--; }
static void unskipcol(int c){ L[R[c]]=c; R[L[c]]=c; if(S[c]==0) deadcount++; }

static int solrows[400]; static int soln=0;
static int globalbest=-1;
static int bestrows[400]; static int bestn=0;
static int timedout=0;

static void writebest(int *rows,int n){
  FILE*f=fopen("/work/p/best.txt","w");
  for(int i=0;i<n;i++){
    for(int k=0;k<7;k++){
      int cell=rc[rows[i]][k];
      fprintf(f,"%d %d ",cell/N,cell%N);
    }
    fprintf(f,"\n");
  }
  fclose(f);
}

/* Decision DFS: cover everything with at most H holes. */
static int dfs(void){
  nodes++;
  if((nodes&2047)==0){ if(now()>tlimit){ timedout=1; return 0; } }
  if(holes+deadcount>H) return 0;
  if(R[0]==0){ return 1; }
  /* choose min column */
  int c=-1,bestv=1<<30;
  for(int j=R[0];j!=0;j=R[j]){ int s=S[j]; if(s<bestv){bestv=s;c=j; if(s==0)break;} }
  if(bestv==0){
    holes++; skipcol(c); int ok=dfs(); if(ok) return 1; unskipcol(c); holes--;
    return 0;
  }
  /* gather rows in column c */
  int cnt=0; int rlist[128];
  for(int i=D[c];i!=c;i=D[i]) rlist[cnt++]=i;
  /* random rotate */
  if(cnt>1){ int st=rnd()%cnt; /* rotate array */ int tmp2[128]; for(int i=0;i<cnt;i++) tmp2[i]=rlist[(i+st)%cnt]; memcpy(rlist,tmp2,cnt*sizeof(int)); }
  for(int t=0;t<cnt;t++){
    int i=rlist[t];
    /* cover all columns of row i */
    int cols[7],nc=0;
    int first=i;
    for(int j=R[first];;j=R[j]){ cols[nc++]=COL[j]; if(R[j]==first) break; }
    cols[nc++]=COL[first];
    for(int k=0;k<nc;k++) cover(cols[k]);
    solrows[soln++]=ROW[first];
    if(dfs()) return 1;
    soln--;
    for(int k=nc-1;k>=0;k--) uncover(cols[k]);
    if(timedout) return 0;
  }
  if(holes+1+deadcount<=H){
    holes++; skipcol(c); int ok=dfs(); if(ok) return 1; unskipcol(c); holes--;
  }
  return 0;
}

/* greedy: pick min column, place a random row among the ones maximizing coverage of scarce columns */
static int greedyonce(int *out,int *outn){
  /* reset */
  nodecount=NC+1;
  L[0]=NC;R[0]=1;
  for(int j=1;j<=NC;j++){ U[j]=D[j]=j; L[j]=j-1; R[j]=j+1; S[j]=0; }
  R[NC]=0;
  for(int i=0;i<nrows;i++){
    for(int k=0;k<7;k++){
      int nd=nodecount++; int c=rc[i][k]+1;
      COL[nd]=c; ROW[nd]=i;
      U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd; S[c]++;
      if(k==0){ L[nd]=nd; R[nd]=nd; }
      else { int pr=nd-1; L[nd]=pr; R[nd]=R[pr]; L[R[pr]]=nd; R[pr]=nd; }
    }
  }
  int n=0; holes=0;
  while(R[0]!=0){
    int c=-1,bestv=1<<30;
    for(int j=R[0];j!=0;j=R[j]){ int s=S[j]; if(s<bestv){bestv=s;c=j; if(s==0)break;} }
    if(bestv==0){ skipcol(c); holes++; continue; }
    int cnt=0; static int rl[128];
    for(int i=D[c];i!=c;i=D[i]) rl[cnt++]=i;
    int pick;
    if(cnt==1) pick=rl[0];
    else {
      /* score rows by sum of 1/S of columns, pick max with randomness */
      double bs=-1; int bi=0;
      for(int t=0;t<cnt;t++){
        int i=rl[t]; double sc=0;
        int first=i;
        for(int j=first;;j=R[j]){ sc+=1.0/S[COL[j]]; if(R[j]==first) break; }
        sc += 1e-6*(double)(rnd()&1023);
        if(sc>bs){bs=sc;bi=i;}
      }
      pick=bi;
    }
    int cols[7],nc=0; int first=pick;
    for(int j=R[first];;j=R[j]){ cols[nc++]=COL[j]; if(R[j]==first) break; }
    cols[nc++]=COL[first];
    for(int k=0;k<nc;k++) cover(cols[k]);
    out[n++]=ROW[first];
  }
  *outn=n;
  return n;
}

int main(int argc,char**argv){
  clock_gettime(CLOCK_MONOTONIC,&t0);
  double budget = argc>1?atof(argv[1]):20.0;
  if(argc>2) rngstate=atoi(argv[2]);
  buildorients();
  buildplacements();
  fprintf(stderr,"orients=%d rows=%d\n",nor,nrows);
  int tmprows[400],tn;
  int bestn2=0; int bestsave[400];
  /* greedy phase */
  while(now()<budget*0.25){
    greedyonce(tmprows,&tn);
    if(tn>bestn2){ bestn2=tn; memcpy(bestsave,tmprows,tn*sizeof(int));
      writebest(bestsave,bestn2);
      fprintf(stderr,"greedy best %d t=%.2f\n",bestn2,now()); }
  }
  /* improvement phase: iterative decision DFS */
  globalbest=bestn2; bestn=bestn2; memcpy(bestrows,bestsave,bestn2*sizeof(int));
  H = NC - 7*(globalbest+1);
  while(H>=0 && now()<budget){
    /* rebuild dlx fresh */
    nodecount=NC+1;
    L[0]=NC;R[0]=1;
    for(int j=1;j<=NC;j++){ U[j]=D[j]=j; L[j]=j-1; R[j]=j+1; S[j]=0; }
    R[NC]=0;
    for(int i=0;i<nrows;i++){
      for(int k=0;k<7;k++){
        int nd=nodecount++; int c=rc[i][k]+1;
        COL[nd]=c; ROW[nd]=i;
        U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd; S[c]++;
        if(k==0){ L[nd]=nd; R[nd]=nd; }
        else { int pr=nd-1; L[nd]=pr; R[nd]=R[pr]; L[R[pr]]=nd; R[pr]=nd; }
      }
    }
    holes=0; soln=0; nodes=0; timedout=0; deadcount=0; for(int j=1;j<=NC;j++) if(S[j]==0) deadcount++;
    tlimit = budget;
    int ok=dfs();
    if(ok){
      globalbest = soln;
      memcpy(bestrows,solrows,soln*sizeof(int)); bestn=soln;
      writebest(bestrows,bestn);
      fprintf(stderr,"DFS found %d (H=%d) t=%.2f nodes=%ld\n",bestn,H,now(),nodes);
      H = NC - 7*(globalbest+1);
    } else {
      fprintf(stderr,"DFS fail H=%d t=%.2f nodes=%ld timeout=%d\n",H,now(),nodes,timedout);
      if(timedout) break;
      /* proven impossible at this H: means no solution with this many pieces; increase H */
      H += 7;
    }
  }
  fprintf(stderr,"final best %d\n",globalbest);
  return 0;
}
