#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define MAXPL 20000
#define MAXPC 400

static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

void addori(int s[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int k=0;k<nori;k++){int eq=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){eq=0;break;}if(eq)return;}
  memcpy(ori[nori],t,sizeof(t)); nori++;
}
void build(){
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    addori(nxt);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-nxt[i][0];mir[i][1]=nxt[i][1];}
    addori(mir);
    memcpy(cur,nxt,sizeof(nxt));
  }
}

int pc[MAXPL][7]; int npl=0;
int cs[CELLS+1], cl[MAXPL*7];

unsigned char occ[CELLS];
int owner[CELLS];
int cur[MAXPC][7]; int ncur=0;
int best[MAXPC][7]; int nbest=0;

void savebest(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]/N,best[i][j]%N); fprintf(f,"\n");}
  fclose(f);
}

static inline void place(int depth,int*p){
  for(int j=0;j<7;j++){occ[p[j]]=1; owner[p[j]]=depth; cur[depth][j]=p[j];}
}
static inline void unplace(int depth){
  for(int j=0;j<7;j++){occ[cur[depth][j]]=0; owner[cur[depth][j]]=-1;}
}
void try_record(){
  if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur); printf("best=%d\n",nbest); fflush(stdout); savebest(); }
}

// ---------------- LNS ----------------
int rlist[1200]; int rn; int rmap[CELLS];
int fp[200][7]; int nfp=0; int bfp[200][7]; int nbfp=0;
long long nodes=0, nodelimit=0;
int need;

int first_empty(){
  for(int i=0;i<rn;i++) if(!occ[rlist[i]]) return i;
  return -1;
}
void fdfs(int depth){
  if(nfp>nbfp){ nbfp=nfp; memcpy(bfp,fp,sizeof(int)*7*nfp); }
  if(nodes++>nodelimit) return;
  int fe=first_empty();
  if(fe<0) return;
  int cnt=0;
  for(int i=fe;i<rn;i++) if(!occ[rlist[i]]) cnt++;
  if(depth + cnt/7 <= nbfp) return;
  if(depth + cnt/7 < need) return;
  int c=rlist[fe];
  for(int k=cs[c];k<cs[c+1];k++){
    int q=cl[k]; int ok=1;
    for(int j=0;j<7;j++){int x=pc[q][j]; if(rmap[x]<0||occ[x]){ok=0;break;}}
    if(!ok) continue;
    for(int j=0;j<7;j++){occ[pc[q][j]]=1; fp[nfp][j]=pc[q][j];}
    nfp++;
    fdfs(depth+1);
    nfp--;
    for(int j=0;j<7;j++) occ[pc[q][j]]=0;
    if(nodes++>nodelimit) return;
  }
  // skip this cell
  occ[c]=2;
  fdfs(depth);
  occ[c]=0;
}

// greedy fill entire board, randomized
int greedy(){
  memset(occ,0,sizeof(occ)); for(int i=0;i<CELLS;i++) owner[i]=-1;
  ncur=0;
  for(int c=0;c<CELLS;c++){
    if(occ[c]) continue;
    int cand[200], nc=0;
    for(int k=cs[c];k<cs[c+1];k++){
      int q=cl[k]; int ok=1;
      for(int j=0;j<7;j++) if(occ[pc[q][j]]){ok=0;break;}
      if(ok) cand[nc++]=q;
    }
    if(nc==0) continue;
    int pick=cand[rndi(nc)];
    place(ncur,pc[pick]); ncur++;
  }
  return ncur;
}

int main(int argc,char**argv){
  build();
  double timelimit = argc>1?atof(argv[1]):60.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  rs=seed*2654435761ULL+88172645463325252ULL;
  for(int i=0;i<20;i++) rnd();
  // placements
  for(int o=0;o<nori;o++){
    int w=0,h=0;
    for(int j=0;j<7;j++){if(ori[o][j][0]>w)w=ori[o][j][0]; if(ori[o][j][1]>h)h=ori[o][j][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      for(int j=0;j<7;j++) pc[npl][j]=(ori[o][j][1]+dy)*N+(ori[o][j][0]+dx);
      npl++;
    }
  }
  int cnt[CELLS]; memset(cnt,0,sizeof(cnt));
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cnt[pc[p][j]]++;
  cs[0]=0; for(int c=0;c<CELLS;c++) cs[c+1]=cs[c]+cnt[c];
  int fill[CELLS]; memcpy(fill,cs,sizeof(cnt));
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cl[fill[pc[p][j]]++]=p;
  printf("npl=%d\n",npl);

  clock_t t0=clock();
  // initial greedy restarts
  int tries=0;
  while(1){
    greedy(); tries++;
    try_record();
    if((double)(clock()-t0)/CLOCKS_PER_SEC > timelimit*0.15) break;
  }
  printf("greedy tries=%d best=%d\n",tries,nbest); fflush(stdout);

  // LNS
  long long it=0;
  int stall=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
    it++;
    // pick random center and radius
    int cx=rndi(N), cy=rndi(N);
    int rad=3+rndi(6);
    rn=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      if(abs(x-cx)<=rad && abs(y-cy)<=rad){ rmap[x*N+y]=0; } else rmap[x*N+y]=-1;
    }
    // gather pieces intersecting region
    int rem[200]; int nrem=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      int c=x*N+y;
      if(rmap[c]==0 && owner[c]>=0){
        int pid=owner[c]; int seen=0;
        for(int i=0;i<nrem;i++) if(rem[i]==pid){seen=1;break;}
        if(!seen) rem[nrem++]=pid;
      }
    }
    if(nrem==0 || nrem>150) continue;
    // region = region cells + removed piece cells
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) rmap[cur[rem[i]][j]]=0;
    // remove pieces: swap-remove from cur (careful with indices)
    // first mark removed by clearing occupancy
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++){occ[cur[rem[i]][j]]=0; owner[cur[rem[i]][j]]=-1;}
    // save removed piece data
    static int remdata[200][7];
    for(int i=0;i<nrem;i++) memcpy(remdata[i],cur[rem[i]],sizeof(int)*7);
    // compact cur: keep non-removed
    static unsigned char isrem[MAXPC];
    memset(isrem,0,sizeof(isrem));
    for(int i=0;i<nrem;i++){
      // find index in cur matching rem[i] -> we use rem[] indices directly
    }
    // rebuild cur excluding indices in rem
    {
      static int tmp[MAXPC][7]; int nt=0;
      // mark indices
      static unsigned char mk[MAXPC]; memset(mk,0,sizeof(mk));
      for(int i=0;i<nrem;i++) mk[rem[i]]=1;
      for(int i=0;i<ncur;i++) if(!mk[i]) memcpy(tmp[nt++],cur[i],sizeof(int)*7);
      memcpy(cur,tmp,sizeof(int)*7*nt); ncur=nt;
      for(int i=0;i<ncur;i++) for(int j=0;j<7;j++) owner[cur[i][j]]=i;
    }
    // build rlist
    rn=0;
    for(int c=0;c<CELLS;c++) if(rmap[c]==0 && !occ[c]) rlist[rn++]=c;
    // reindex rmap
    {
      static int m2[CELLS];
      for(int i=0;i<rn;i++) m2[rlist[i]]=i;
      // rmap semantics: >=0 means in region. keep as is (0)
    }
    nfp=0; nbfp=0; nodes=0;
    need = nrem; // accept if we can place at least nrem pieces
    nodelimit = 3000 + 200*nrem;
    fdfs(0);
    if(nbfp>=nrem){
      for(int i=0;i<nbfp;i++){ memcpy(cur[ncur],bfp[i],sizeof(int)*7); for(int j=0;j<7;j++){occ[bfp[i][j]]=1; owner[bfp[i][j]]=ncur;} ncur++; }
      if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur); printf("best=%d it=%lld t=%.1f\n",nbest,it,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); savebest(); }
      stall=0;
    } else {
      // restore
      for(int i=0;i<nrem;i++){ memcpy(cur[ncur],remdata[i],sizeof(int)*7); for(int j=0;j<7;j++){occ[remdata[i][j]]=1; owner[remdata[i][j]]=ncur;} ncur++; }
      stall++;
    }
  }
  printf("final best=%d iters=%lld\n",nbest,it);
  return 0;
}
