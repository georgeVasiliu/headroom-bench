#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 400
#define MAXP 60000
#define MAXWC 400
#define MAXCAND 5000
#define MAXINC 40000
#define MAXCELL 2400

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
static double nowcpu(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

/* window state */
static int lidx[MAXCELL];
static int wcell[MAXWC];
static int nwc;
static unsigned char wfree[MAXWC];
static int candlist[MAXCAND][7];
static int candp[MAXCAND];
static int nwcand;
static int cstart[MAXWC+1], clist[MAXINC];
static int cnt[MAXWC];
static unsigned char feas[MAXCAND];
static int ustack[MAXCAND*3]; static int utop;
static int wcur[300], wbestn, wbestl[300];
static long long nodes, nodelim;
static int wabort;
static int tmpc[MAXCAND];

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static void addshape(int c[7][2]){
  int mx=100,my=100;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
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
  nsh=0; int c[7][2];
  for(int i=0;i<7;i++){c[i][0]=base[i][0];c[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=c[i][1];nxt[i][1]=-c[i][0];}
    for(int i=0;i<7;i++){c[i][0]=nxt[i][0];c[i][1]=nxt[i][1];}
    addshape(c);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-c[i][0];mir[i][1]=c[i][1];}
    addshape(mir);
  }
}
static void build_placements(void){
  np=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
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

/* ---------- greedy ---------- */
static int feasg[MAXP], cntg[MAXCELL];
static void greedy_fill(void){
  for(int p=0;p<np;p++){
    int ok=1;
    for(int j=0;j<7;j++) if(occ[Pc[p][j]]){ok=0;break;}
    feasg[p]=ok;
  }
  for(int c=0;c<NC;c++) cntg[c]=0;
  for(int p=0;p<np;p++) if(feasg[p]) for(int j=0;j<7;j++) cntg[Pc[p][j]]++;
  for(;;){
    int bc=-1,bv=1<<30;
    for(int c=0;c<NC;c++) if(!occ[c]){int v=cntg[c]; if(v>0&&v<bv){bv=v;bc=c;}}
    if(bc<0) break;
    int k=0;
    for(int i=Cstart[bc];i<Cstart[bc+1];i++){int p=Clist[i]; if(feasg[p]) tmpc[k++]=p;}
    if(k==0){cntg[bc]=0;continue;}
    int p=tmpc[ri(k)];
    place(p);
    for(int j=0;j<7;j++){
      int c=Pc[p][j];
      for(int i=Cstart[c];i<Cstart[c+1];i++){
        int q=Clist[i];
        if(feasg[q]){feasg[q]=0; for(int t=0;t<7;t++) cntg[Pc[q][t]]--;}
      }
    }
  }
}

/* ---------- window DFS ---------- */
static int placeCand(int j){
  int sp=utop;
  for(int q=0;q<7;q++) wfree[candlist[j][q]]=0;
  for(int q=0;q<7;q++){
    int li=candlist[j][q];
    for(int t=cstart[li];t<cstart[li+1];t++){
      int k=clist[t];
      if(feas[k]){feas[k]=0;for(int u=0;u<7;u++) cnt[candlist[k][u]]--;ustack[utop++]=k;}
    }
  }
  return sp;
}
static void undoTo(int sp){
  while(utop>sp){int k=ustack[--utop];feas[k]=1;for(int u=0;u<7;u++) cnt[candlist[k][u]]++;}
}
static void wdfs(int npl){
  if(wabort) return;
  if(++nodes>nodelim){wabort=1;return;}
  int nf=0;
  for(int i=0;i<nwc;i++) if(wfree[i]) nf++;
  int bi=-1,bn=1<<30;
  for(int i=0;i<nwc;i++) if(wfree[i]){int v=cnt[i];if(v<bn){bn=v;bi=i;}}
  if(bi<0){
    if(npl>wbestn){wbestn=npl;memcpy(wbestl,wcur,sizeof(int)*npl);}
    return;
  }
  if(npl+nf/7<=wbestn) return;
  int k=0;
  for(int t=cstart[bi];t<cstart[bi+1];t++){int j=clist[t];if(feas[j])tmpc[k++]=j;}
  for(int i=k-1;i>0;i--){int j=ri(i+1);int a=tmpc[i];tmpc[i]=tmpc[j];tmpc[j]=a;}
  for(int i=0;i<k;i++){
    int j=tmpc[i];
    int sp=placeCand(j);
    wcur[npl]=candp[j];
    wdfs(npl+1);
    undoTo(sp);
    for(int q=0;q<7;q++) wfree[candlist[j][q]]=1;
    if(wabort) return;
  }
  /* hole branch */
  {
    int sp=utop;
    wfree[bi]=0;
    for(int t=cstart[bi];t<cstart[bi+1];t++){
      int kk=clist[t];
      if(feas[kk]){feas[kk]=0;for(int u=0;u<7;u++) cnt[candlist[kk][u]]--;ustack[utop++]=kk;}
    }
    wdfs(npl);
    undoTo(sp);
    wfree[bi]=1;
  }
}

static int refill(int x0,int y0,int w_,int h_,long long lim,int allowequal){
  if(w_>W)w_=W; if(h_>H)h_=H;
  if(w_<1)w_=1; if(h_<1)h_=1;
  if(x0<0)x0=0; if(y0<0)y0=0;
  if(x0+w_>W)x0=W-w_; if(y0+h_>H)y0=H-h_;
  int x1=x0+w_,y1=y0+h_;
  stamp++;
  static int remlist[MAXN];
  int nrem=0;
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
    int c=y*W+x;
    if(pieceof[c]){int pi=pieceof[c]-1;if(mark[pi]!=stamp){mark[pi]=stamp;remlist[nrem++]=pi;}}
  }
  static int baseline[MAXN]; int nbase=0;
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
    if(!occ[c]){lidx[c]=nwc;wcell[nwc]=c;nwc++;}
  }
  /* candidates */
  stamp++; nwcand=0;
  for(int i=0;i<nwc;i++){
    int c=wcell[i];
    for(int t=Cstart[c];t<Cstart[c+1];t++){
      int p=Clist[t];
      if(pmark[p]==stamp) continue;
      int ok=1;
      for(int q=0;q<7;q++){int cc=Pc[p][q];if(occ[cc]||lidx[cc]<0){ok=0;break;}}
      if(ok){
        pmark[p]=stamp;
        candp[nwcand]=p;
        for(int q=0;q<7;q++) candlist[nwcand][q]=lidx[Pc[p][q]];
        nwcand++;
      }
    }
  }
  for(int i=0;i<=nwc;i++) cstart[i]=0;
  for(int j=0;j<nwcand;j++)for(int q=0;q<7;q++) cstart[candlist[j][q]+1]++;
  for(int i=0;i<nwc;i++) cstart[i+1]+=cstart[i];
  {
    int pos[MAXWC+1];
    memcpy(pos,cstart,sizeof(int)*(nwc+1));
    for(int j=0;j<nwcand;j++)for(int q=0;q<7;q++) clist[pos[candlist[j][q]]++]=j;
  }
  for(int j=0;j<nwcand;j++) feas[j]=1;
  for(int i=0;i<nwc;i++){cnt[i]=0;wfree[i]=1;}
  for(int j=0;j<nwcand;j++)for(int q=0;q<7;q++) cnt[candlist[j][q]]++;
  utop=0; nodes=0; wabort=0; nodelim=lim;
  wbestn=nbase-(allowequal?1:0);
  memcpy(wbestl,baseline,sizeof(int)*(nbase<300?nbase:300));
  wdfs(0);
  int got;
  if(wbestn<nbase){got=nbase;for(int i=0;i<nbase;i++) place(baseline[i]);}
  else{got=wbestn;for(int i=0;i<wbestn;i++) place(wbestl[i]);}
  for(int i=0;i<nwc;i++) lidx[wcell[i]]=-1;
  return got;
}

static void load_seed(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return;
  char line[8192];
  while(fgets(line,sizeof line,f)){
    int v[14];int n=0;char*p=line;
    while(n<14){while(*p==' '||*p=='\t')p++;if(*p=='\n'||*p=='\0'||*p=='\r')break;v[n++]=(int)strtol(p,&p,10);}
    if(n<14) continue;
    int cells[7];for(int i=0;i<7;i++) cells[i]=v[2*i+1]*W+v[2*i];
    int cmin=cells[0];for(int i=1;i<7;i++) if(cells[i]<cmin)cmin=cells[i];
    for(int t=Cstart[cmin];t<Cstart[cmin+1];t++){
      int pp=Clist[t];int ok=1;
      for(int i=0;i<7;i++){int found=0;for(int j=0;j<7;j++) if(Pc[pp][j]==cells[i]){found=1;break;}if(!found){ok=0;break;}}
      if(ok){place(pp);break;}
    }
  }
  fclose(f);
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<nbest;i++){
    int p=bestp[i];
    for(int j=0;j<7;j++){int c=Pc[p][j];fprintf(f,"%d %d%s",c%W,c/W,j<6?" ":"\n");}
  }
  fclose(f);
}

int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  const char*outf=argv[3];
  double tl=argc>4?atof(argv[4]):60.0;
  if(argc>5) rs=rs*1000003ULL+strtoull(argv[5],0,10);
  int maxwin=argc>6?atoi(argv[6]):16;
  NC=W*H;
  occ=malloc(NC);pieceof=malloc(sizeof(int)*NC);
  memset(occ,0,NC);
  for(int i=0;i<NC;i++) pieceof[i]=0;
  memset(mark,0,sizeof(mark)); memset(pmark,0,sizeof(pmark));
  for(int i=0;i<MAXCELL;i++) lidx[i]=-1;
  build_shapes();build_placements();build_csr();
  double t0=nowcpu();
  const char*seedf=getenv("SEED");
  if(seedf){
    for(int i=0;i<NC;i++){occ[i]=0;pieceof[i]=0;}
    ncur=0;
    load_seed(seedf);
    nbest=ncur; memcpy(bestp,ppl,sizeof(int)*ncur); save(outf);
    fprintf(stderr,"seed loaded: %d pieces\n",ncur);
    long long it=0;
    while(nowcpu()-t0<tl){
      it++;
      int mw=maxwin<W?maxwin:W, mh=maxwin<H?maxwin:H;
      int w_=6+ri(mw>6?mw-5:1), h_=6+ri(mh>6?mh-5:1);
      if(w_>W)w_=W; if(h_>H)h_=H;
      int x0,y0,use=ri(100);
      if(use<75){
        int c=-1;
        for(int t=0;t<80;t++){int cc=ri(NC);if(!occ[cc]){c=cc;break;}}
        if(c<0){x0=ri(W-w_+1>0?W-w_+1:1);y0=ri(H-h_+1>0?H-h_+1:1);}
        else{x0=(c%W)-ri(w_);y0=(c/W)-ri(h_);}
      } else {x0=ri(W-w_+1>0?W-w_+1:1);y0=ri(H-h_+1>0?H-h_+1:1);}
      long long lim=2000+(long long)ri(60000);
      refill(x0,y0,w_,h_,lim,(ri(100)<50));
      if(ncur>nbest){nbest=ncur;memcpy(bestp,ppl,sizeof(int)*ncur);save(outf);
        fprintf(stderr,"[%6.1fs] SEEDLNS it %lld -> %d (%dx%d at %d,%d)\n",nowcpu()-t0,it,ncur,w_,h_,x0,y0);}
      if(nbest>=NC/7) break;
    }
    fprintf(stderr,"best=%d\n",nbest);
    save(outf);
    return 0;
  }
  int trial=0;
  while(1){
    if(nowcpu()-t0>tl) break;
    trial++;
    for(int i=0;i<NC;i++){occ[i]=0;pieceof[i]=0;}
    ncur=0;
    greedy_fill();
    if(ncur>nbest){nbest=ncur;memcpy(bestp,ppl,sizeof(int)*ncur);save(outf);
      fprintf(stderr,"[%6.1fs] greedy %d -> %d\n",nowcpu()-t0,trial,ncur);}
    double tstart=nowcpu();
    double tlim=0.25*tl;
    long long it=0;
    while(nowcpu()-tstart<tlim && nowcpu()-t0<tl){
      it++;
      int mw=maxwin<W?maxwin:W, mh=maxwin<H?maxwin:H;
      int w_=6+ri(mw>6?mw-5:1), h_=6+ri(mh>6?mh-5:1);
      if(w_>W)w_=W; if(h_>H)h_=H;
      int x0,y0,use=ri(100);
      if(use<70){
        int c=-1;
        for(int t=0;t<80;t++){int cc=ri(NC);if(!occ[cc]){c=cc;break;}}
        if(c<0){x0=ri(W-w_+1>0?W-w_+1:1);y0=ri(H-h_+1>0?H-h_+1:1);}
        else{x0=(c%W)-ri(w_);y0=(c/W)-ri(h_);}
      } else {x0=ri(W-w_+1>0?W-w_+1:1);y0=ri(H-h_+1>0?H-h_+1:1);}
      long long lim=1000+(long long)ri(30000);
      refill(x0,y0,w_,h_,lim,(ri(100)<50));
      if(ncur>nbest){nbest=ncur;memcpy(bestp,ppl,sizeof(int)*ncur);save(outf);
        fprintf(stderr,"[%6.1fs] LNS trial %d it %lld -> %d (%dx%d)\n",nowcpu()-t0,trial,it,ncur,w_,h_);}
      if(nbest>=NC/7) break;
    }
    if(nbest>=NC/7) break;
    if(trial>300) break;
  }
  fprintf(stderr,"best=%d\n",nbest);
  save(outf);
  return 0;
}
