#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXPL 20000
#define LOC 400
#define MAXROWS 4000
#define MAXUNDO 3000000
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
static int pcells[MAXPL][7]; static int npl=0;
static int shoff[8], shw[8], shh[8];
static int cellstart[NC+1], celllist[MAXPL*7];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }
static unsigned char occ[NC];
static int chosen[MAXPL]; static int nchosen=0;
static void build(){
  npl=0;
  for(int s=0;s<8;s++){
    int w=0,h=0; for(int i=0;i<7;i++){ if(SH[s][i][0]>w)w=SH[s][i][0]; if(SH[s][i][1]>h)h=SH[s][i][1]; }
    w++;h++; shw[s]=w; shh[s]=h; shoff[s]=npl;
    for(int oy=0;oy+h<=N;oy++) for(int ox=0;ox+w<=N;ox++){ int id=npl++; for(int i=0;i<7;i++) pcells[id][i]=(oy+SH[s][i][1])*N+(ox+SH[s][i][0]); }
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
static int contact(int p){ int s=0; for(int i=0;i<7;i++){ int c=pcells[p][i]; int x=c%N,y=c/N;
  if(x>0&&occ[c-1])s++; if(x<N-1&&occ[c+1])s++; if(y>0&&occ[c-N])s++; if(y<N-1&&occ[c+N])s++; } return s; }
static int bestcnt=0; static int bestsol[MAXPL]; static int nbest=0;
static clock_t T0;
static void saveme(const char*fn){
  FILE*f=fopen(fn,"w"); for(int i=0;i<nbest;i++){int p=bestsol[i]; for(int j=0;j<7;j++){int c=pcells[p][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n");} fclose(f);
}
static void greedy(int *cells,int nc){
  for(int k=0;k<nc;k++){
    int c=cells[k]; if(occ[c]) continue;
    int opts[80],no=0;
    for(int t=cellstart[c];t<cellstart[c+1]&&no<80;t++){int p=celllist[t]; if(feasible(p)) opts[no++]=p;}
    if(!no) continue;
    int bc=opts[rnd(no)],bv=-1;
    for(int i=0;i<no;i++){ int v=contact(opts[i]); if(v>bv||(v==bv&&(xrand()&1))){bv=v;bc=opts[i];} }
    place(bc);
  }
}
/* ---------- window exact solver ---------- */
static int L;                 /* local cells */
static int gcell[LOC];        /* local -> global */
static int lmap[NC];          /* global -> local or -1 (only for window cells) */
static int rowc[MAXROWS][7]; static int nrows;
static int rlstart[LOC+1], rllist[MAXROWS*7];
static short wcnt[LOC];
static unsigned char wst[LOC];  /* 0 free,1 piece,2 dead */
static int freect, cur, wbest;
static int currows[128], bestrows[128]; static int bestnrow;
static int rowbad[MAXROWS], rowstamp=0;
static int undoc[2*MAXUNDO]; static int nundo;
static long nodes=0, nodelimit=0, nodelimit_local=0;
static void undo_to(int mark){
  while(nundo>mark){ wcnt[undoc[nundo-1]]++; nundo--; }
}
static void kill_rows(int *cells,int k){
  rowstamp++;
  for(int i=0;i<k;i++){ int c=cells[i];
    for(int t=rlstart[c];t<rlstart[c+1];t++){ int r=rllist[t];
      if(rowbad[r]!=rowstamp){ rowbad[r]=rowstamp;
        for(int j=0;j<7;j++){ wcnt[rowc[r][j]]--; undoc[nundo++]=rowc[r][j]; } } } }
}
static int rowok(int r){ for(int j=0;j<7;j++) if(wst[rowc[r][j]]) return 0; return 1; }
static void rec(){
  nodes++;
  if(nodes>nodelimit_local) return;
  if(cur + freect/7 <= wbest) return;
  int bc=-1,bv=1000000;
  for(int c=0;c<L;c++) if(wst[c]==0){ if(wcnt[c]<bv){bv=wcnt[c];bc=c; if(bv<=1)break;} }
  if(bc<0){ if(cur>wbest){ wbest=cur; bestnrow=cur; memcpy(bestrows,currows,sizeof(int)*cur);} return; }
  int mark=nundo;
  if(bv==0){
    wst[bc]=2; freect--; kill_rows(&bc,1);
    rec();
    undo_to(mark); wst[bc]=0; freect++;
    return;
  }
  for(int t=rlstart[bc];t<rlstart[bc+1];t++){
    int r=rllist[t]; if(!rowok(r)) continue;
    for(int j=0;j<7;j++) wst[rowc[r][j]]=1;
    freect-=7; kill_rows(rowc[r],7); currows[cur++]=r;
    rec();
    cur--;
    undo_to(mark);
    for(int j=0;j<7;j++) wst[rowc[r][j]]=0;
    freect+=7;
    if(nodes>nodelimit_local) return;
  }
  /* leave bc uncovered */
  wst[bc]=2; freect--; kill_rows(&bc,1);
  rec();
  undo_to(mark); wst[bc]=0; freect++;
}
/* solve window: returns number of pieces placed; fills outrows */
static int solve_window(int *wincells,int m,int *blockedcnt){
  L=0; memset(lmap,0xff,sizeof(int)*NC);
  for(int i=0;i<m;i++){ gcell[L]=wincells[i]; lmap[wincells[i]]=L; L++; }
  /* collect rows fully inside window */
  nrows=0;
  for(int s=0;s<8;s++){
    /* iterate placements of shape s whose cells all inside */
    int w=shw[s],h=shh[s];
    for(int t=0;t<m;t++){ (void)t; break; }
  }
  /* simpler: iterate all placements and test membership */
  for(int p=0;p<npl;p++){
    int ok=1;
    for(int j=0;j<7;j++) if(lmap[pcells[p][j]]<0){ok=0;break;}
    if(!ok) continue;
    if(nrows>=MAXROWS) break;
    for(int j=0;j<7;j++) rowc[nrows][j]=lmap[pcells[p][j]];
    nrows++;
  }
  /* CSR for rows */
  static int c3[LOC];
  memset(c3,0,sizeof(int)*LOC);
  for(int r=0;r<nrows;r++) for(int j=0;j<7;j++) c3[rowc[r][j]]++;
  rlstart[0]=0; for(int c=0;c<L;c++) rlstart[c+1]=rlstart[c]+c3[c];
  static int pp[LOC]; memcpy(pp,rlstart,sizeof(int)*LOC);
  for(int r=0;r<nrows;r++) for(int j=0;j<7;j++) rllist[pp[rowc[r][j]]++]=r;
  /* init state: blocked cells are pre-occupied */
  memset(wst,0,sizeof(unsigned char)*LOC);
  freect=L;
  for(int c=0;c<L;c++){ if(occ[gcell[c]]){ wst[c]=2; freect--; } }
  /* counts */
  nundo=0; rowstamp=0; memset(rowbad,0,sizeof(int)*nrows);
  for(int c=0;c<L;c++) wcnt[c]=0;
  for(int r=0;r<nrows;r++){ int ok=1; for(int j=0;j<7;j++) if(wst[rowc[r][j]]){ok=0;break;} if(ok) for(int j=0;j<7;j++) wcnt[rowc[r][j]]++; }
  cur=0; wbest=0; bestnrow=0; nodes=0;
  rec();
  /* place best rows */
  for(int i=0;i<bestnrow;i++){ int r=bestrows[i]; int gg[7]; for(int j=0;j<7;j++) gg[j]=gcell[rowc[r][j]];
     /* find placement id: all 7 global cells; use mapping */
     /* we stored rows in the order of p loop; recover p by searching celllist of first cell */
     int found=-1;
     for(int t=cellstart[gg[0]];t<cellstart[gg[0]+1];t++){ int p=celllist[t]; int match=1;
       for(int j=0;j<7;j++){ int q; for(q=0;q<7;q++) if(pcells[p][q]==gg[j]) break; if(q==7){match=0;break;} }
       if(match){found=p;break;} }
     if(found>=0) place(found);
  }
  return bestnrow;
}

static int find_placement(int *cells){
  int minx=1000,miny=1000;
  for(int i=0;i<7;i++){int x=cells[i]%N,y=cells[i]/N; if(x<minx)minx=x; if(y<miny)miny=y;}
  for(int s=0;s<8;s++){
    int match=1;
    for(int i=0;i<7;i++){ int dx=cells[i]%N-minx, dy=cells[i]/N-miny; int f=0;
      for(int j=0;j<7;j++) if(SH[s][j][0]==dx&&SH[s][j][1]==dy){f=1;break;}
      if(!f){match=0;break;} }
    if(match){ int w=shw[s]; return shoff[s]+miny*(N-w+1)+minx; }
  }
  return -1;
}
static int load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return 0;
  char line[4096]; nchosen=0; memset(occ,0,sizeof(occ));
  while(fgets(line,sizeof(line),f)){
    int v[14],k=0; char*p=line;
    while(k<14){ while(*p&&(*p<'0'||*p>'9'))p++; if(!*p)break; v[k++]=strtol(p,&p,10); }
    if(k<14) continue;
    int cells[7]; for(int i=0;i<7;i++) cells[i]=v[2*i+1]*N+v[2*i];
    int id=find_placement(cells); if(id<0){ fclose(f); return 0; }
    place(id);
  }
  fclose(f); return nchosen;
}

int main(int argc,char**argv){
  build();
  double timelimit=argc>1?atof(argv[1]):10.0;
  long seed=argc>2?atol(argv[2]):12345;
  int winmin=argc>3?atoi(argv[3]):7;
  int winmax=argc>4?atoi(argv[4]):11;
  nodelimit=argc>5?atol(argv[5]):20000;
  rs^=(unsigned long long)seed*2654435761ULL;
  T0=clock();
  static int order[NC]; for(int i=0;i<NC;i++)order[i]=i;
  { int l=load("start.txt"); if(l>0){ bestcnt=l; nbest=l; memcpy(bestsol,chosen,sizeof(int)*l); fprintf(stderr,"loaded %d\n",l);} }
  for(long it=0; it< (bestcnt>0?0:100000000L);it++){
    memset(occ,0,sizeof(occ)); nchosen=0;
    for(int i=NC-1;i>0;i--){int j=rnd(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    greedy(order,NC);
    if(nchosen>bestcnt){bestcnt=nchosen;nbest=nchosen;memcpy(bestsol,chosen,sizeof(int)*nchosen);saveme("best.txt");}
    if((double)(clock()-T0)/CLOCKS_PER_SEC>timelimit*0.10) break;
  }
  memcpy(chosen,bestsol,sizeof(int)*nbest); nchosen=nbest;
  memset(occ,0,sizeof(occ)); for(int i=0;i<nchosen;i++) for(int j=0;j<7;j++) occ[pcells[chosen[i]][j]]=1;
  static int wincells[LOC]; static unsigned char inset[NC];
  long iter=0;
  int nwin=0;
  while((double)(clock()-T0)/CLOCKS_PER_SEC<timelimit){
    iter++;
    int w,h,ox0,oy0;
    int r100=rnd(100);
    if(r100<45){ /* targeted at a hole */
      int c=-1; for(int t=0;t<400;t++){int cc=rnd(NC); if(!occ[cc]){c=cc;break;}}
      if(c<0) c=rnd(NC);
      w=winmin+rnd(winmax-winmin+3); h=winmin+rnd(winmax-winmin+3);
      if(w>N)w=N; if(h>N)h=N;
      int cx=c%N, cy=c/N;
      ox0=cx-w/2; oy0=cy-h/2;
      if(ox0<0)ox0=0; if(oy0<0)oy0=0; if(ox0+w>N)ox0=N-w; if(oy0+h>N)oy0=N-h;
    } else if(r100<85){ w=winmin+rnd(winmax-winmin+1); h=winmin+rnd(winmax-winmin+1); ox0=rnd(N-w+1); oy0=rnd(N-h+1); }
    else { w=winmax+1+rnd(5); h=winmax+1+rnd(5); if(w>N)w=N; if(h>N)h=N; ox0=rnd(N-w+1); oy0=rnd(N-h+1); }
    long nl = (long)w*h*nodelimit/80; if(nl<nodelimit) nl=nodelimit; nodelimit_local=nl;
    int ox=ox0, oy=oy0;
    memset(inset,0,sizeof(inset));
    int m=0;
    for(int y=oy;y<oy+h;y++) for(int x=ox;x<ox+w;x++){ inset[y*N+x]=1; wincells[m++]=y*N+x; }
    /* remove pieces fully inside window; count old */
    static int plist[MAXPL], removed[MAXPL];
    memcpy(plist,chosen,sizeof(int)*nchosen);
    int np0=nchosen,nrem=0,kept=0;
    for(int i=0;i<np0;i++){ int p=plist[i]; int allin=1;
      for(int j=0;j<7;j++) if(!inset[pcells[p][j]]){allin=0;break;}
      if(allin) removed[nrem++]=p; else chosen[kept++]=p; }
    nchosen=kept;
    for(int i=0;i<nrem;i++) unplace(removed[i]);
    int got=solve_window(wincells,m,NULL);
    int newn=kept+got;
    if(newn>=np0){
      nwin++;
      if(newn>bestcnt){bestcnt=newn;nbest=newn;memcpy(bestsol,chosen,sizeof(int)*nchosen);saveme("best.txt");
        printf("it %ld best %d t=%.2f win=%dx%d\n",iter,bestcnt,(double)(clock()-T0)/CLOCKS_PER_SEC,w,h);fflush(stdout);}
    } else {
      for(int i=kept;i<nchosen;i++) unplace(chosen[i]);
      nchosen=kept;
      for(int i=0;i<nrem;i++) place(removed[i]);
    }
  }
  printf("FINAL %d\n",bestcnt); nbest=bestcnt; saveme("best.txt");
  return 0;
}
