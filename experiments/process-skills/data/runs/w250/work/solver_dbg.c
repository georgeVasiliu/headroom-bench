#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 400
#define MAXP 60000
#define MAXW 400

static int W=47,H=47,NC;
static int shp[8][7][2], nsh=0;
static int np=0;
static int Pc[MAXP][7];
static int *Cstart,*Clist;
static unsigned char *occ;
static int *pieceof;
static int ppl[MAXN], ncur=0;
static int mark[MAXN], pmark[MAXP], stamp=0;
static int bestp[MAXN], nbest=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int n){return (int)(rnd()%(unsigned long long)n);}

static double nowcpu(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec+1e-9*ts.tv_nsec;
}

/* ---------- setup ---------- */
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static void addshape(int c[7][2]){
  int mx=100,my=100;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
  /* sort cells */
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
      int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int s=0;s<nsh;s++){
    int same=1;
    for(int i=0;i<7;i++) if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1]){same=0;break;}
    if(same) return;
  }
  for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}
  nsh++;
}

static void build_shapes(void){
  nsh=0;
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nxt[i][0];cur[i][1]=nxt[i][1];}
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
}

static void build_placements(void){
  np=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
      if(np>=MAXP){fprintf(stderr,"too many placements\n");exit(1);}
      for(int i=0;i<7;i++) Pc[np][i]=(shp[s][i][1]+dy)*W+(shp[s][i][0]+dx);
      np++;
    }
  }
}

static void build_csr(void){
  Cstart=calloc(NC+1,sizeof(int));
  for(int p=0;p<np;p++)for(int j=0;j<7;j++) Cstart[Pc[p][j]+1]++;
  for(int c=0;c<NC;c++) Cstart[c+1]+=Cstart[c];
  Clist=malloc(sizeof(int)*(Cstart[NC]+1));
  int *pos=malloc(sizeof(int)*(NC+1));
  memcpy(pos,Cstart,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int j=0;j<7;j++) Clist[pos[Pc[p][j]]++]=p;
  free(pos);
}

static void place(int p){
  for(int j=0;j<7;j++){int c=Pc[p][j];occ[c]=1;pieceof[c]=ncur+1;}
  ppl[ncur++]=p;
}
static void unplace_last(void){
  ncur--; int p=ppl[ncur];
  for(int j=0;j<7;j++){int c=Pc[p][j];occ[c]=0;pieceof[c]=0;}
}

/* ---------- greedy ---------- */
static int feas[MAXP], cnt[3000];
static int tmpc[MAXP];
static void greedy_fill(void){
  for(int p=0;p<np;p++){
    int ok=1;
    for(int j=0;j<7;j++) if(occ[Pc[p][j]]){ok=0;break;}
    feas[p]=ok;
  }
  for(int c=0;c<NC;c++) cnt[c]=0;
  for(int p=0;p<np;p++) if(feas[p]) for(int j=0;j<7;j++) cnt[Pc[p][j]]++;
  for(;;){
    int bc=-1,bv=1<<30;
    for(int c=0;c<NC;c++) if(!occ[c]){int v=cnt[c]; if(v>0&&v<bv){bv=v;bc=c;}}
    if(bc<0) break;
    int k=0;
    for(int i=Cstart[bc];i<Cstart[bc+1];i++){int p=Clist[i]; if(feas[p]) tmpc[k++]=p;}
    if(k==0){cnt[bc]=0;continue;}
    int p=tmpc[ri(k)];
    place(p);
    for(int j=0;j<7;j++){
      int c=Pc[p][j];
      for(int i=Cstart[c];i<Cstart[c+1];i++){
        int q=Clist[i];
        if(feas[q]){feas[q]=0; for(int t=0;t<7;t++) cnt[Pc[q][t]]--;}
      }
    }
  }
}

/* ---------- window refill DFS ---------- */
static int ww,hh,wx0,wy0;
static int wcid[MAXW],nwc;
static int wcmap[3000];
static unsigned char wlfree[MAXW];
static int wcand[6000],nwcand;
static int wcstart[MAXW+1],wclist[60000];
static int wcur[80],wplaced,wbestn,wbestl[80];
static long long wnodes,wlimit;
static int wabort;
static int wtmp[6000];
static int lastnbase=0;

static void wdfs(void){
  if(wabort) return;
  if(++wnodes>wlimit){wabort=1;return;}
  int nleft=0;
  for(int i=0;i<nwc;i++) if(wlfree[i]) nleft++;
  if(nleft==0){
    if(wplaced>wbestn){wbestn=wplaced;memcpy(wbestl,wcur,sizeof(int)*wplaced);}
    return;
  }
  if(wplaced+nleft/7<=wbestn) return;
  int bi=-1,bn=1<<30;
  for(int i=0;i<nwc;i++){
    if(!wlfree[i]) continue;
    int c2=0;
    for(int t=wcstart[i];t<wcstart[i+1];t++){
      int j=wclist[t];int ok=1;
      for(int q=0;q<7;q++){int li=wcmap[Pc[wcand[j]][q]];if(li<0||!wlfree[li]){ok=0;break;}}
      if(ok){c2++;if(c2>=bn)break;}
    }
    if(c2<bn){bn=c2;bi=i;if(c2==0)break;}
  }
  if(bi<0){ if(wplaced>wbestn){wbestn=wplaced;memcpy(wbestl,wcur,sizeof(int)*wplaced);} return; }
  /* collect feasible candidates for cell bi */
  int k=0;
  for(int t=wcstart[bi];t<wcstart[bi+1];t++){
    int j=wclist[t];int ok=1;
    for(int q=0;q<7;q++){int li=wcmap[Pc[wcand[j]][q]];if(li<0||!wlfree[li]){ok=0;break;}}
    if(ok) wtmp[k++]=wcand[j];
  }
  /* shuffle */
  for(int i=k-1;i>0;i--){int j=ri(i+1);int a=wtmp[i];wtmp[i]=wtmp[j];wtmp[j]=a;}
  for(int i=0;i<k;i++){
    int p=wtmp[i];
    for(int q=0;q<7;q++) wlfree[wcmap[Pc[p][q]]]=0;
    wcur[wplaced++]=p;
    wdfs();
    wplaced--;
    for(int q=0;q<7;q++) wlfree[wcmap[Pc[p][q]]]=1;
    if(wabort) return;
  }
  /* hole branch */
  wlfree[bi]=0;
  wdfs();
  wlfree[bi]=1;
}

/* returns number of pieces in window after refill; updates board */
static int refill(int x0,int y0,int w_,int h_,long long nodelim,int allowequal){
  int x1=x0+w_,y1=y0+h_;
  if(x1>W)x1=W; if(y1>H)y1=H;
  if(x0<0)x0=0; if(y0<0)y0=0;
  stamp++;
  int nrem=0;
  static int remlist[MAXN];
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
    int c=y*W+x;
    if(pieceof[c]){int pi=pieceof[c]-1;if(mark[pi]!=stamp){mark[pi]=stamp;remlist[nrem++]=pi;}}
  }
  /* record removed placements for baseline */
  int baseline[MAXN]; int nbase=0;
  for(int i=0;i<nrem;i++) baseline[nbase++]=ppl[remlist[i]];
  for(int i=0;i<nrem;i++){
    int p=ppl[remlist[i]];
    for(int j=0;j<7;j++){int c=Pc[p][j];occ[c]=0;pieceof[c]=0;}
  }
  int kk=0;
  for(int i=0;i<ncur;i++) if(mark[i]!=stamp) ppl[kk++]=ppl[i];
  ncur=kk;
  for(int i=0;i<ncur;i++){int p=ppl[i];for(int j=0;j<7;j++) pieceof[Pc[p][j]]=i+1;}
  /* free cells */
  nwc=0;
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
    int c=y*W+x;
    if(!occ[c]){wcid[nwc]=c;wcmap[c]=nwc;wlfree[nwc]=1;nwc++;}
  }
  /* candidates */
  stamp++;
  nwcand=0;
  for(int i=0;i<nwc;i++){
    int c=wcid[i];
    for(int t=Cstart[c];t<Cstart[c+1];t++){
      int p=Clist[t];
      if(pmark[p]==stamp) continue;
      int ok=1;
      for(int q=0;q<7;q++){int cc=Pc[p][q];if(occ[cc]||wcmap[cc]<0){ok=0;break;}}
      if(ok){pmark[p]=stamp;wcand[nwcand++]=p;}
    }
  }
  /* local CSR */
  for(int i=0;i<=nwc;i++) wcstart[i]=0;
  for(int j=0;j<nwcand;j++)for(int q=0;q<7;q++) wcstart[wcmap[Pc[wcand[j]][q]]+1]++;
  for(int i=0;i<nwc;i++) wcstart[i+1]+=wcstart[i];
  int *pos=malloc(sizeof(int)*(nwc+1));
  memcpy(pos,wcstart,sizeof(int)*(nwc+1));
  for(int j=0;j<nwcand;j++)for(int q=0;q<7;q++) wclist[pos[wcmap[Pc[wcand[j]][q]]]++]=j;
  free(pos);
  wplaced=0; wnodes=0; wabort=0; wlimit=nodelim;
  lastnbase=nbase;
  wbestn = nbase - (allowequal?1:0);
  memcpy(wbestl,baseline,sizeof(int)*nbase);
  if(nwc>0) wdfs();
  int got=wbestn;
  for(int i=0;i<wbestn;i++) place(wbestl[i]);
  /* clear maps */
  for(int i=0;i<nwc;i++) wcmap[wcid[i]]=-1;
  return got;
}

static void init_maps(void){
  for(int i=0;i<3000;i++) wcmap[i]=-1;
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<nbest;i++){
    int p=bestp[i];
    for(int j=0;j<7;j++){
      int c=Pc[p][j];
      fprintf(f,"%d %d",c%W,c/W);
      if(j<6) fputc(' ',f);
    }
    fputc('\n',f);
  }
  fclose(f);
}

int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: solver W H outfile [timelimit] [seed] [maxwin]\n");return 1;}
  W=atoi(argv[1]);H=atoi(argv[2]);
  const char*outf=argv[3];
  double tl = argc>4?atof(argv[4]):60.0;
  if(argc>5) rs=rs*1000003ULL+strtoull(argv[5],0,10);
  int maxwin = argc>6?atoi(argv[6]):11;
  NC=W*H;
  occ=malloc(NC); pieceof=malloc(sizeof(int)*NC);
  for(int i=0;i<NC;i++){occ[i]=0;pieceof[i]=0;}
  for(int i=0;i<MAXN;i++){mark[i]=0;ppl[i]=0;bestp[i]=0;}
  build_shapes();
  build_placements();
  build_csr();
  init_maps();
  fprintf(stderr,"W=%d H=%d shapes=%d placements=%d\n",W,H,nsh,np);
  double t0=nowcpu();
  /* restarts of greedy + LNS */
  int trial=0;
  long long totalnodes=0;
  while(1){
    double el=nowcpu()-t0;
    if(el>tl) break;
    trial++;
    /* clear board */
    for(int i=0;i<NC;i++){occ[i]=0;pieceof[i]=0;}
    ncur=0;
    greedy_fill();
    if(ncur>nbest){nbest=ncur;memcpy(bestp,ppl,sizeof(int)*ncur);save(outf);
      fprintf(stderr,"[%6.1fs] greedy trial %d -> %d\n",el,trial,ncur);}
    if(nbest==NC/7) break;
    /* LNS on this solution */
    double tstart=nowcpu();
    double tlim = (trial<=3)? 0.10*tl : 0.35*tl;
    long long it=0;
    while(1){
      double e2=nowcpu()-tstart;
      if(e2>tlim || nowcpu()-t0>tl) break;
      it++;
      int w_ = 5+ri(maxwin-4);
      int h_ = 5+ri(maxwin-4);
      int x0,y0;
      /* focus near a random empty cell half the time */
      if((ri(100)<60)){
        int c=ri(NC);
        if(occ[c]){ /* pick random empty cell by sampling */
          int found=-1;
          for(int t=0;t<50;t++){int cc=ri(NC);if(!occ[cc]){found=cc;break;}}
          c=found;
        }
        if(c>=0){x0=(c%W)-w_/2;y0=(c/W)-h_/2;} else {x0=ri(W-w_+1);y0=ri(H-h_+1);}
      } else { x0=ri(W-w_+1); y0=ri(H-h_+1); }
      if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w_>W)x0=W-w_; if(y0+h_>H)y0=H-h_;
      long long lim = 300+ (long long)ri(1500);
      int got=refill(x0,y0,w_,h_,lim,(ri(100)<40));
      if(getenv("DBG")) fprintf(stderr,"it %lld win %d,%d %dx%d nbase=%d got=%d ncur=%d nodes=%lld\n",it,x0,y0,w_,h_,lastnbase,got,ncur,wnodes);
      totalnodes+=wnodes;
      if(ncur>nbest){nbest=ncur;memcpy(bestp,ppl,sizeof(int)*ncur);save(outf);
        fprintf(stderr,"[%6.1fs] LNS trial %d it %lld -> %d (win %dx%d)\n",nowcpu()-t0,trial,it,ncur,w_,h_);}
      if(nbest>=NC/7) break;
    }
    if(nbest>=NC/7) break;
    if(trial>=200) break;
  }
  fprintf(stderr,"best=%d nodes=%lld\n",nbest,totalnodes);
  save(outf);
  return 0;
}
