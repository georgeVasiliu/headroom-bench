#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int pcells[MAXP][7];
static int NP=0;
static int cellstart[NC+1];
static int *celllist;
static int blockcnt[MAXP];
static int feas[NC];
static char used[NC];
static int placed[400]; static int nplaced;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static int bestholes=99999; static int bestpl[400]; static int bestn;

static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec/1e9; }

static void place_piece(int pid){
  placed[nplaced++]=pid;
  for(int i=0;i<7;i++) used[pcells[pid][i]]=1;
  for(int i=0;i<7;i++){
    int c=pcells[pid][i];
    for(int k=cellstart[c];k<cellstart[c+1];k++){
      int p=celllist[k];
      if(blockcnt[p]==0){
        for(int j=0;j<7;j++){ int c2=pcells[p][j]; if(!used[c2]) feas[c2]--; }
      }
      blockcnt[p]++;
    }
  }
}

static void recompute(void){
  memset(blockcnt,0,sizeof(int)*NP);
  for(int c=0;c<NC;c++) if(used[c])
    for(int k=cellstart[c];k<cellstart[c+1];k++) blockcnt[celllist[k]]++;
  for(int c=0;c<NC;c++) feas[c]=0;
  for(int c=0;c<NC;c++) if(!used[c])
    for(int k=cellstart[c];k<cellstart[c+1];k++) if(blockcnt[celllist[k]]==0) feas[c]++;
}

/* greedy fill: returns hole count */
static int greedy(void){
  for(;;){
    int bc=-1, bf=1<<30, ties=0;
    for(int c=0;c<NC;c++){
      if(used[c]) continue;
      int f=feas[c];
      if(f<=0) continue;
      if(f<bf){ bf=f; bc=c; ties=1; }
      else if(f==bf){ ties++; if(rndi(ties)==0) bc=c; }
    }
    if(bc<0) break;
    /* collect feasible placements covering bc, pick random */
    int cnt=0; int cand[64];
    for(int k=cellstart[bc];k<cellstart[bc+1] && cnt<64;k++){
      int p=celllist[k];
      if(blockcnt[p]==0) cand[cnt++]=p;
    }
    if(cnt==0) break;
    int pid=cand[rndi(cnt)];
    place_piece(pid);
  }
  int h=0; for(int c=0;c<NC;c++) if(!used[c]) h++;
  return h;
}

int main(int argc,char**argv){
  double tl = (argc>1)? atof(argv[1]) : 30.0;
  double t0=now();
  /* build placements */
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int nshapes=0;
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int mir=0;mir<2;mir++){
      for(int i=0;i<7;i++){ tmp[i][0]= mir? -cur[i][0] : cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=999,my=999;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      int norm[7][2];
      for(int i=0;i<7;i++){ norm[i][0]=tmp[i][0]-mx; norm[i][1]=tmp[i][1]-my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        if(norm[b][0]<norm[a][0]||(norm[b][0]==norm[a][0]&&norm[b][1]<norm[a][1])){
          int t=norm[a][0];norm[a][0]=norm[b][0];norm[b][0]=t;
          t=norm[a][1];norm[a][1]=norm[b][1];norm[b][1]=t;}
      }
      int dup=0;
      for(int s=0;s<nshapes;s++){ int eq=1; for(int i=0;i<7;i++) if(shapes[s][i][0]!=norm[i][0]||shapes[s][i][1]!=norm[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=norm[i][0];shapes[nshapes][i][1]=norm[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
  for(int s=0;s<nshapes;s++){
    int maxx=0,maxy=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>maxx)maxx=shapes[s][i][0]; if(shapes[s][i][1]>maxy)maxy=shapes[s][i][1]; }
    for(int dy=0; dy+maxy<N; dy++) for(int dx=0; dx+maxx<N; dx++){
      for(int i=0;i<7;i++) pcells[NP][i]=(shapes[s][i][1]+dy)*N+(shapes[s][i][0]+dx);
      NP++;
    }
  }
  /* CSR cellplace */
  for(int c=0;c<=NC;c++) cellstart[c]=0;
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++) cellstart[pcells[p][i]+1]++;
  for(int c=0;c<NC;c++) cellstart[c+1]+=cellstart[c];
  celllist=malloc(sizeof(int)*(size_t)cellstart[NC]);
  int *fill=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++) fill[c]=cellstart[c];
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++){ int c=pcells[p][i]; celllist[fill[c]++]=p; }
  free(fill);
  fprintf(stderr,"NP=%d\n",NP);

  int it=0;
  /* initial greedy */
  memset(used,0,NC); nplaced=0; recompute();
  int h=greedy();
  if(h<bestholes){bestholes=h;bestn=nplaced;memcpy(bestpl,placed,sizeof(int)*nplaced);}
  fprintf(stderr,"init holes=%d pieces=%d\n",h,nplaced);

  while(now()-t0<tl && bestholes>4){
    it++;
    /* ruin: pick a random empty cell */
    int holes[NC], nh=0;
    for(int c=0;c<NC;c++) if(!used[c]) holes[nh++]=c;
    if(nh==0) break;
    int hc=holes[rndi(nh)];
    int hx=hc%N, hy=hc/N;
    int R=1+rndi(3);
    /* remove pieces near */
    int keep[400], nk=0;
    for(int i=0;i<nplaced;i++){
      int pid=placed[i], near=0;
      for(int j=0;j<7;j++){ int x=pcells[pid][j]%N, y=pcells[pid][j]/N;
        if(abs(x-hx)<=R && abs(y-hy)<=R){near=1;break;} }
      if(!near) keep[nk++]=pid;
    }
    memset(used,0,NC);
    int saved[400]; int ns=nplaced;
    memcpy(saved,placed,sizeof(int)*nplaced);
    nplaced=0;
    for(int i=0;i<nk;i++) for(int j=0;j<7;j++) used[pcells[keep[i]][j]]=1;
    /* store kept list */
    int keepl[400]; memcpy(keepl,keep,sizeof(int)*nk);
    nplaced=0;
    recompute();
    /* re-place kept pieces */
    for(int i=0;i<nk;i++){ /* just mark as placed list */ }
    nplaced=nk; memcpy(placed,keepl,sizeof(int)*nk);
    /* Note: blockcnt/feas already account for kept pieces (used cells) */
    int h2=greedy();
    h=h2;
    if(h2<bestholes){
      bestholes=h2; bestn=nplaced; memcpy(bestpl,placed,sizeof(int)*nplaced);
      fprintf(stderr,"it=%d holes=%d pieces=%d t=%.1f\n",it,h2,nplaced,now()-t0);
    }
  }
  fprintf(stderr,"bestholes=%d bestn=%d iters=%d\n",bestholes,bestn,it);
  FILE*f=fopen("/work/greedy_out.txt","w");
  for(int i=0;i<bestn;i++){
    for(int j=0;j<7;j++){ int c=pcells[bestpl[i]][j]; fprintf(f,"%d %d ",c%N,c/N); }
    fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}
