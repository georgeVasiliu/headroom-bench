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
static char freec[NC];
static int placed[400]; static int nplaced;
static int bestHoles=99999; static int bestPl[400]; static int bestN=0;
static unsigned long long rs=987654321987ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec/1e9; }
static double t0;

static void savebest(void){
  char fn[128]; snprintf(fn,sizeof fn,"/work/best.txt");
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestN;i++){ for(int j=0;j<7;j++){int c=pcells[bestPl[i]][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
  fclose(f);
}

static int cand[512];
static int nplaced_list[400];

/* scan-order greedy from current free state; returns holes */
static int greedy(void){
  int c=0;
  while(c<NC){
    if(!freec[c]){ c++; continue; }
    int nc=0;
    for(int k=cellstart[c];k<cellstart[c+1];k++){
      int p=celllist[k]; int ok=1;
      for(int j=0;j<7;j++) if(!freec[pcells[p][j]]){ok=0;break;}
      if(ok && nc<500) cand[nc++]=p;
    }
    if(nc==0){ freec[c]=0; c++; continue; }
    int p=cand[rndi(nc)];
    for(int j=0;j<7;j++) freec[pcells[p][j]]=0;
    placed[nplaced++]=p;
    c++;
  }
  int h=0; for(int c2=0;c2<NC;c2++) if(!freec[c2]) h++;
  /* freec=0 means covered or hole; count holes = NC - 7*nplaced */
  h = NC - 7*nplaced;
  return h;
}

int main(int argc,char**argv){
  double tl=(argc>1)?atof(argv[1]):40.0;
  if(argc>2) rs=1000003ULL*(unsigned)atoi(argv[2])+7;
  t0=now();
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
      for(int s=0;s<nshapes;s++){int eq=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=norm[i][0]||shapes[s][i][1]!=norm[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=norm[i][0];shapes[nshapes][i][1]=norm[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
  for(int s=0;s<nshapes;s++){
    int maxx=0,maxy=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>maxx)maxx=shapes[s][i][0];if(shapes[s][i][1]>maxy)maxy=shapes[s][i][1];}
    for(int dy=0;dy+maxy<N;dy++)for(int dx=0;dx+maxx<N;dx++){
      for(int i=0;i<7;i++) pcells[NP][i]=(shapes[s][i][1]+dy)*N+(shapes[s][i][0]+dx);
      NP++;
    }
  }
  for(int c=0;c<=NC;c++) cellstart[c]=0;
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++) cellstart[pcells[p][i]+1]++;
  for(int c=0;c<NC;c++) cellstart[c+1]+=cellstart[c];
  celllist=malloc(sizeof(int)*(size_t)cellstart[NC]);
  int *fill=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++) fill[c]=cellstart[c];
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++){int c=pcells[p][i];celllist[fill[c]++]=p;}
  free(fill);


  { FILE *fs=fopen("/work/start.txt","r");
    if(fs){ int np2=0; memset(freec,1,NC); nplaced=0;
      for(;;){ int v[14],cnt=0;
        for(int i=0;i<14;i++){ if(fscanf(fs,"%d",&v[i])!=1){cnt=-1;break;} cnt++; }
        if(cnt<14) break;
        int mx=99,my=99;
        for(int i=0;i<7;i++){ if(v[2*i]<mx)mx=v[2*i]; if(v[2*i+1]<my)my=v[2*i+1]; }
        int nc[7]; for(int i=0;i<7;i++) nc[i]=(v[2*i+1]-my)*N+(v[2*i]-mx);
        for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(nc[b]<nc[a]){int t=nc[a];nc[a]=nc[b];nc[b]=t;}
        int pid=-1;
        for(int p=0;p<NP&&pid<0;p++){ int tmpc[7],pmx=99,pmy=99;
          for(int j=0;j<7;j++){ int x=pcells[p][j]%N,y=pcells[p][j]/N; if(x<pmx)pmx=x; if(y<pmy)pmy=y; }
          for(int j=0;j<7;j++){ int x=pcells[p][j]%N-pmx,y=pcells[p][j]/N-pmy; tmpc[j]=y*N+x; }
          for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(tmpc[b]<tmpc[a]){int t=tmpc[a];tmpc[a]=tmpc[b];tmpc[b]=t;}
          int eq=1; for(int j=0;j<7;j++) if(tmpc[j]!=nc[j]){eq=0;break;}
          if(eq) pid=p; }
        if(pid<0){ fprintf(stderr,"start parse fail\n"); break; }
        for(int j=0;j<7;j++) freec[pcells[pid][j]]=0;
        placed[nplaced++]=pid; np2++; }
      fclose(fs);
      if(nplaced>0){ bestN=nplaced; bestHoles=NC-7*nplaced; memcpy(bestPl,placed,sizeof(int)*nplaced);
        fprintf(stderr,"loaded %d pieces holes=%d\n",np2,bestHoles); } } }

  long long restarts=0;
  /* phase 1: fresh randomized greedy restarts */
  while(now()-t0<tl*0.03 && bestN==0){
    memset(freec,1,NC); nplaced=0;
    int h=greedy();
    restarts++;
    if(h<bestHoles){ bestHoles=h; bestN=nplaced; memcpy(bestPl,placed,sizeof(int)*nplaced); savebest();
      fprintf(stderr,"restart %lld holes=%d pieces=%d t=%.1f\n",restarts,h,nplaced,now()-t0); }
    if(bestHoles<=4) break;
  }
  fprintf(stderr,"phase1 done restarts=%lld best=%d pieces=%d\n",restarts,bestHoles,bestN);

  /* phase 2: ruin & recreate with threshold acceptance */
  int curPl[400]; int curN=bestN; int curH=bestHoles;
  memcpy(curPl,bestPl,sizeof(int)*bestN);
  int stall=0;
  while(now()-t0<tl && bestHoles>4){
    restarts++;
    memset(freec,1,NC); nplaced=0;
    for(int i=0;i<curN;i++){ int p=curPl[i]; for(int j=0;j<7;j++) freec[pcells[p][j]]=0; placed[nplaced++]=p; }
    int holes[NC], nh=0;
    for(int c=0;c<NC;c++) if(freec[c]) holes[nh++]=c;
    if(nh==0) break;
    int hc = (rndi(3)!=0)? holes[rndi(nh)] : rndi(NC);
    int hx=hc%N, hy=hc/N;
    int R=3+rndi(6);
    int keep[400], nk=0;
    for(int i=0;i<nplaced;i++){
      int p=placed[i]; int near=0;
      for(int j=0;j<7;j++){ int x=pcells[p][j]%N,y=pcells[p][j]/N; if(abs(x-hx)<=R&&abs(y-hy)<=R){near=1;break;} }
      if(!near) keep[nk++]=p;
    }
    memset(freec,1,NC); nplaced=0;
    for(int i=0;i<nk;i++){ int p=keep[i]; for(int j=0;j<7;j++) freec[pcells[p][j]]=0; placed[nplaced++]=p; }
    int h2=greedy();
    if(h2<bestHoles){ bestHoles=h2; bestN=nplaced; memcpy(bestPl,placed,sizeof(int)*nplaced); savebest();
      fprintf(stderr,"ruin %lld holes=%d pieces=%d t=%.1f\n",restarts,h2,nplaced,now()-t0); stall=0; }
    else stall++;
    if(h2<=curH+1 || rndi(50)==0){ curH=h2; curN=nplaced; memcpy(curPl,placed,sizeof(int)*nplaced); }
    else if(h2<curH){ curH=h2; curN=nplaced; memcpy(curPl,placed,sizeof(int)*nplaced); }
  }
  fprintf(stderr,"DONE best=%d pieces=%d restarts=%lld\n",bestHoles,bestN,restarts);
  return 0;
}
