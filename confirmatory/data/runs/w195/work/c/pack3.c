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
static int pnb[MAXPL][4][2]; /* precomputed neighbor cell ids for contact scoring: 4 dirs per cell? */
static int npl=0;
static int cellstart[NC+1], celllist[MAXPL*7];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }

static unsigned char occ[NC];
static int chosen[MAXPL]; static int nchosen=0;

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
}
static inline int feasible(int p){ for(int i=0;i<7;i++) if(occ[pcells[p][i]]) return 0; return 1; }
static inline void place(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=1; chosen[nchosen++]=p; }
static inline void unplace(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=0; }

static int contact(int p){
  int s=0;
  for(int i=0;i<7;i++){ int c=pcells[p][i]; int x=c%N,y=c/N;
    if(x>0&&occ[c-1])s++; if(x<N-1&&occ[c+1])s++; if(y>0&&occ[c-N])s++; if(y<N-1&&occ[c+N])s++; }
  return s;
}

static int bestcnt=0; static int bestsol[MAXPL]; static int nbest=0;
static clock_t T0;
static void saveme(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){int p=bestsol[i]; for(int j=0;j<7;j++){int c=pcells[p][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n");}
  fclose(f);
}

static int order[NC];
static void shuffle(int*a,int n){for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=a[i];a[i]=a[j];a[j]=t;}}

int mode=1; /* 0 random choice, 1 contact-max */

static void greedy(int *cells,int nc){
  for(int k=0;k<nc;k++){
    int c=cells[k]; if(occ[c]) continue;
    int opts[64],no=0;
    for(int t=cellstart[c];t<cellstart[c+1]&&no<64;t++){int p=celllist[t]; if(feasible(p)) opts[no++]=p;}
    if(!no) continue;
    int pick=opts[rnd(no)];
    if(mode==1){ int bc=-1,bv=-1;
      for(int i=0;i<no;i++){ int v=contact(opts[i]); if(v>bv||(v==bv&&rnd(2))){bv=v;bc=opts[i];} }
      pick=bc; }
    place(pick);
  }
}

int main(int argc,char**argv){
  build();
  double timelimit = argc>1? atof(argv[1]):10.0;
  mode = argc>2? atoi(argv[2]):1;
  long restarts = argc>3? atol(argv[3]):200;
  T0=clock();
  for(int i=0;i<NC;i++) order[i]=i;
  for(long it=0; it<restarts; it++){
    memset(occ,0,sizeof(occ)); nchosen=0;
    shuffle(order,NC); greedy(order,NC);
    if(nchosen>bestcnt){bestcnt=nchosen;nbest=nchosen;memcpy(bestsol,chosen,sizeof(int)*nchosen);printf("R%ld %d t=%.2f\n",it,bestcnt,(double)(clock()-T0)/CLOCKS_PER_SEC);fflush(stdout);saveme();}
    if((double)(clock()-T0)/CLOCKS_PER_SEC>timelimit*0.4) break;
  }
  /* local search */
  memcpy(chosen,bestsol,sizeof(int)*nbest); nchosen=nbest;
  memset(occ,0,sizeof(occ)); for(int i=0;i<nchosen;i++) for(int j=0;j<7;j++) occ[pcells[chosen[i]][j]]=1;
  static int plist[MAXPL]; static int removed[MAXPL]; static int newpl[MAXPL];
  static unsigned char inset[NC];
  long iter=0;
  int fail=0;
  while((double)(clock()-T0)/CLOCKS_PER_SEC<timelimit){
    iter++;
    int w=5+rnd(14), h=5+rnd(14);
    int ox=rnd(N-w+1), oy=rnd(N-h+1);
    memset(inset,0,sizeof(inset));
    for(int y=oy;y<oy+h;y++) for(int x=ox;x<ox+w;x++) inset[y*N+x]=1;
    memcpy(plist,chosen,sizeof(int)*nchosen);
    int np0=nchosen, nrem=0, kept=0;
    for(int i=0;i<np0;i++){int p=plist[i]; int hit=0;
      for(int j=0;j<7;j++) if(inset[pcells[p][j]]){hit=1;break;}
      if(hit) removed[nrem++]=p; else chosen[kept++]=p;}
    nchosen=kept;
    for(int i=0;i<nrem;i++) unplace(removed[i]);
    /* fill window cells in random order */
    int nw=0; static int wc[NC];
    for(int y=oy;y<oy+h;y++) for(int x=ox;x<ox+w;x++) wc[nw++]=y*N+x;
    shuffle(wc,nw);
    greedy(wc,nw);
    if(nchosen>=np0){
      fail=0;
      if(nchosen>bestcnt){bestcnt=nchosen;nbest=nchosen;memcpy(bestsol,chosen,sizeof(int)*nchosen);printf("LS %ld %d t=%.2f\n",iter,bestcnt,(double)(clock()-T0)/CLOCKS_PER_SEC);fflush(stdout);saveme();}
    } else {
      for(int i=kept;i<nchosen;i++) unplace(chosen[i]);
      nchosen=kept;
      for(int i=0;i<nrem;i++) place(removed[i]);
    }
  }
  printf("FINAL %d\n",bestcnt);
  nbest=bestcnt; saveme();
  return 0;
}
