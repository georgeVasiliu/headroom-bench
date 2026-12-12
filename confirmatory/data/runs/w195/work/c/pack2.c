#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000

static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}},
};
static int pcells[MAXPL][7];
static int npl=0;
static int cellstart[NC+1], celllist[MAXPL*7];
static int plstart[MAXPL]; /* unused */

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }

static unsigned char occ[NC];
static short cnt[NC];        /* feasible placements per cell (only meaningful when !occ) */
static int chosen[MAXPL]; static int nchosen=0;
static int mark[MAXPL]; static int markstamp=0;

static void build(){
  npl=0;
  for(int s=0;s<8;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(SH[s][i][0]>w) w=SH[s][i][0]; if(SH[s][i][1]>h) h=SH[s][i][1]; }
    w++;h++;
    for(int oy=0;oy+h<=N;oy++) for(int ox=0;ox+w<=N;ox++){
      int id=npl++; for(int i=0;i<7;i++) pcells[id][i]=(oy+SH[s][i][1])*N+(ox+SH[s][i][0]);
    }
  }
  static int c2[NC]; memset(c2,0,sizeof(c2));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) c2[pcells[p][i]]++;
  cellstart[0]=0; for(int c=0;c<NC;c++) cellstart[c+1]=cellstart[c]+c2[c];
  static int pos[NC]; memcpy(pos,cellstart,sizeof(pos));
  for(int p=0;p<npl;p++) for(int i=0;i<7;i++) celllist[pos[pcells[p][i]]++]=p;
  memset(mark,0,sizeof(mark));
}
static inline int feasible(int p){ for(int i=0;i<7;i++) if(occ[pcells[p][i]]) return 0; return 1; }
static inline void place(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=1; chosen[nchosen++]=p; }
static inline void unplace(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=0; }

/* recompute counts fully */
static void recount(){ memset(cnt,0,sizeof(cnt)); for(int p=0;p<npl;p++) if(feasible(p)) for(int i=0;i<7;i++) cnt[pcells[p][i]]++; }

/* incremental: after placing p, decrement counts */
static void upd_after_place(int p){
  markstamp++;
  for(int i=0;i<7;i++){ int c=pcells[p][i];
    for(int t=cellstart[c];t<cellstart[c+1];t++){ int q=celllist[t];
      if(mark[q]!=markstamp){ mark[q]=markstamp; for(int j=0;j<7;j++) cnt[pcells[q][j]]--; } } }
}

/* restricted greedy fill inside a cell set (setflag) */
static unsigned char inset[NC];
static int minopts_greedy(){
  int placed=0;
  for(;;){
    int bestc=-1,bestv=1000000;
    for(int c=0;c<NC;c++) if(inset[c]&&!occ[c]){ int v=cnt[c]; if(v>0&&v<bestv){bestv=v;bestc=c; if(v==1)break;} }
    if(bestc<0) break;
    int opts[64],no=0;
    for(int t=cellstart[bestc];t<cellstart[bestc+1]&&no<64;t++){int p=celllist[t]; if(feasible(p)) opts[no++]=p;}
    if(!no) break;
    int p=opts[rnd(no)];
    place(p); upd_after_place(p); placed++;
  }
  return placed;
}

static int bestcnt=0; static int bestsol[MAXPL]; static int nbest=0;
static clock_t T0;
static void saveme(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){int p=bestsol[i]; for(int j=0;j<7;j++){int c=pcells[p][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n");}
  fclose(f);
}

int main(int argc,char**argv){
  build();
  long restarts = argc>1? atol(argv[1]):200;
  double timelimit = argc>2? atof(argv[2]):10.0;
  T0=clock();
  /* construction */
  for(long it=0; it<restarts; it++){
    memset(occ,0,sizeof(occ)); nchosen=0; recount();
    memset(inset,1,sizeof(inset));
    minopts_greedy();
    if(nchosen>bestcnt){ bestcnt=nchosen; nbest=nchosen; memcpy(bestsol,chosen,sizeof(int)*nchosen);
      printf("R%ld best %d t=%.2f\n",it,bestcnt,(double)(clock()-T0)/CLOCKS_PER_SEC); fflush(stdout); saveme(); }
    if((double)(clock()-T0)/CLOCKS_PER_SEC>timelimit*0.5) break;
  }
  printf("construction best %d\n",bestcnt);
  /* local search */
  memcpy(chosen,bestsol,sizeof(int)*nbest); nchosen=nbest;
  memset(occ,0,sizeof(occ)); for(int i=0;i<nchosen;i++) for(int j=0;j<7;j++) occ[pcells[chosen[i]][j]]=1;
  recount();
  long iter=0;
  int cur=nchosen;
  while((double)(clock()-T0)/CLOCKS_PER_SEC<timelimit){
    iter++;
    /* random window */
    int w=6+rnd(11), h=6+rnd(11);
    int ox=rnd(N-w+1), oy=rnd(N-h+1);
    memset(inset,0,sizeof(inset));
    for(int y=oy;y<oy+h;y++) for(int x=ox;x<ox+w;x++) inset[y*N+x]=1;
    /* remove pieces intersecting window */
    static int removed[MAXPL]; int nrem=0;
    int kept=0;
    for(int i=0;i<nchosen;i++){ int p=chosen[i]; int hit=0;
      for(int j=0;j<7;j++) if(inset[pcells[p][j]]){hit=1;break;}
      if(hit) removed[nrem++]=p; else chosen[kept++]=p; }
    nchosen=kept;
    for(int i=0;i<nrem;i++) unplace(removed[i]);
    recount();
    /* fill only with placements fully inside window: emulate by temp inset check inside greedy */
    /* temporarily: restrict placements: check all cells inset in feasible */
    int oldn=nchosen;
    /* custom greedy */
    for(;;){
      int bestc=-1,bestv=1000000;
      for(int c=0;c<NC;c++) if(inset[c]&&!occ[c]){ int v=0;
        for(int t=cellstart[c];t<cellstart[c+1];t++){int p=celllist[t]; int ok=1; for(int j=0;j<7;j++){int cc=pcells[p][j]; if(occ[cc]||!inset[cc]){ok=0;break;}} if(ok)v++;}
        if(v>0&&v<bestv){bestv=v;bestc=c; if(v==1)break;} }
      if(bestc<0)break;
      int opts[64],no=0;
      for(int t=cellstart[bestc];t<cellstart[bestc+1]&&no<64;t++){int p=celllist[t]; int ok=1; for(int j=0;j<7;j++){int cc=pcells[p][j]; if(occ[cc]||!inset[cc]){ok=0;break;}} if(ok)opts[no++]=p;}
      if(!no)break;
      place(opts[rnd(no)]);
    }
    if(nchosen>=oldn){
      if(nchosen>bestcnt){ bestcnt=nchosen; nbest=nchosen; memcpy(bestsol,chosen,sizeof(int)*nchosen); printf("LS iter %ld best %d t=%.2f\n",iter,bestcnt,(double)(clock()-T0)/CLOCKS_PER_SEC); fflush(stdout); saveme(); }
    } else {
      /* revert */
      int newp=chosen+nchosen-oldn; (void)newp;
      for(int i=oldn;i<nchosen;i++) unplace(chosen[i]);
      nchosen=oldn;
      for(int i=0;i<nrem;i++) place(removed[i]);
    }
    recount();
  }
  printf("FINAL %d\n",bestcnt);
  nbest=bestcnt; /* assume bestsol current */
  saveme();
  return 0;
}
