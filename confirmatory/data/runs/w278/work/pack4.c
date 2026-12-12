#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int ori[8][7][2]; static int nori;
static int pc[MAXP][7]; static int np;
static int cs[NC+1]; static int *cl;

static int16_t occ[NC];
static int cnt;
static int16_t bestocc[NC]; static int bestcnt=-1;

static unsigned long rs=88172645463325252UL;
static inline unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int cmpc(const void*a,const void*b){ const int *x=a,*y=b; if(x[0]!=y[0])return x[0]-y[0]; return x[1]-y[1]; }

static void genori(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  nori=0;
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; if(m) x=-x; t[i][0]=x; t[i][1]=y; }
      int mx=99,my=99; for(int i=0;i<7;i++){ if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1]; }
      for(int i=0;i<7;i++){ t[i][0]-=mx; t[i][1]-=my; }
      qsort(t,7,sizeof(int)*2,cmpc);
      int dup=0;
      for(int k=0;k<nori;k++){ int same=1; for(int i=0;i<7;i++) if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){ ori[nori][i][0]=t[i][0]; ori[nori][i][1]=t[i][1]; } nori++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; } memcpy(cur,t2,sizeof(cur));
  }
}

static void genplace(void){
  np=0;
  for(int s=0;s<nori;s++){
    int w=0,h=0; for(int i=0;i<7;i++){ if(ori[s][i][0]>w)w=ori[s][i][0]; if(ori[s][i][1]>h)h=ori[s][i][1]; }
    for(int dy=0;dy+h<N;dy++) for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pc[np][i]=(dy+ori[s][i][1])*N+(dx+ori[s][i][0]);
      np++;
    }
  }
  int *deg=calloc(NC,sizeof(int));
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) deg[pc[p][i]]++;
  cs[0]=0; for(int c=0;c<NC;c++) cs[c+1]=cs[c]+deg[c];
  cl=malloc(sizeof(int)*cs[NC]);
  int *pos=malloc(sizeof(int)*NC); memcpy(pos,cs,sizeof(int)*NC);
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cl[pos[pc[p][i]]++]=p;
  free(deg);free(pos);
}

static inline int feasible(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) if(occ[c[i]]!=-1) return 0; return 1; }
static inline void place(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=p; cnt++; }
static inline void unplace(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=-1; cnt--; }

static void save_best(void){ bestcnt=cnt; memcpy(bestocc,occ,sizeof(occ)); }

static void write_sol(const char*path){
  FILE*f=fopen(path,"w"); int tot=0;
  static int8_t g[NC];
  memset(g,0,sizeof(g));
  for(int p=0;p<np;p++){
    int ok=1; for(int i=0;i<7;i++) if(bestocc[pc[p][i]]!=p || g[pc[p][i]]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) g[pc[p][i]]=1;
    for(int i=0;i<7;i++){ int c=pc[p][i]; fprintf(f,"%d %d%c",c%N,c/N, i==6?'\n':' '); }
    tot++;
  }
  fclose(f);
  fprintf(stderr,"wrote %d pieces to %s\n",tot,path);
}

#define MAXF 2600
static int freedc[MAXF]; static int nfreed;
static int deadc[2200]; static int ndeadc;
static int removed[MAXF]; static int nrem;

static void recreate_min(void){
  ndeadc=0;
  while(1){
    int bestc=-1,bestn=1000;
    for(int k=0;k<nfreed;k++){
      int c=freedc[k]; if(occ[c]!=-1) continue;
      int nf=0;
      for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(nf>=bestn) break; } }
      if(nf<bestn){ bestn=nf; bestc=c; if(nf==0) break; }
    }
    if(bestc<0) break;
    if(bestn==0){ occ[bestc]=-2; deadc[ndeadc++]=bestc; continue; }
    int nf=0,chosen=-1;
    for(int idx=cs[bestc];idx<cs[bestc+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(rndi(nf)==0) chosen=p; } }
    place(chosen);
  }
  for(int k=0;k<ndeadc;k++) occ[deadc[k]]=-1;
  ndeadc=0;
}

static void recreate_rand(void){
  for(int i=nfreed-1;i>0;i--){ int j=rndi(i+1); int t=freedc[i];freedc[i]=freedc[j];freedc[j]=t; }
  for(int k=0;k<nfreed;k++){
    int c=freedc[k]; if(occ[c]!=-1) continue;
    int nf=0, chosen=-1;
    for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(rndi(nf)==0) chosen=p; } }
    if(chosen>=0) place(chosen);
  }
}

static int placedlist[MAXP];

static void collect_placed(void){
  int n=0;
  for(int c=0;c<NC;c++){ int p=occ[c]; if(p>=0){ /* dedupe via check */ } }
  n=0;
  static int8_t mark[MAXP];
  memset(mark,0,sizeof(mark));
  for(int c=0;c<NC;c++){ int p=occ[c]; if(p>=0 && !mark[p]){ mark[p]=1; placedlist[n++]=p; } }
  nrem=n;
}

static int load_init(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return -1;
  char line[4096]; int n=0;
  while(fgets(line,sizeof(line),f)){
    int v[14],k=0; char*p=line;
    while(k<14){ while(*p==' '||*p=='\t'||*p=='\n')p++; if(!*p)break; v[k++]=atoi(p); while(*p>='0'&&*p<='9')p++; }
    if(k<14) continue;
    int cells[7]; for(int i=0;i<7;i++) cells[i]=v[2*i+1]*N+v[2*i];
    /* find placement with same cell set */
    int found=-1;
    for(int idx=cs[cells[0]];idx<cs[cells[0]+1];idx++){
      int p=cl[idx]; int m=0;
      for(int i=0;i<7;i++){ int c=pc[p][i]; int hit=0; for(int j=0;j<7;j++) if(cells[j]==c){hit=1;break;} if(!hit){m=1;break;} }
      if(!m){found=p;break;}
    }
    if(found>=0){ place(found); n++; }
  }
  fclose(f);
  return n;
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):30.0;
  unsigned long seed = argc>2?strtoul(argv[2],0,10):1;
  rs = seed*2654435761UL + 88172645463325252UL; if(!rs) rs=1;
  genori(); genplace();
  fprintf(stderr,"np=%d\n",np);
  clock_t t0=clock();
  memset(occ,0xff,sizeof(occ)); cnt=0;
  int nld = (argc>3)?load_init(argv[3]):-1;
  fprintf(stderr,"loaded %d\n",nld);
  if(cnt>bestcnt) save_best();
  /* initial: min-options greedy from scratch a few times */
  if(nld<100){
  for(int r=0;r<8;r++){
    memset(occ,0xff,sizeof(occ)); cnt=0; nfreed=0;
    for(int c=0;c<NC;c++) freedc[nfreed++]=c;
    recreate_min();
    if(cnt>bestcnt) save_best();
  }
  }
  fprintf(stderr,"init best=%d\n",bestcnt);
  long iter=0, since=0;
  while(1){
    iter++; since++;
    if((iter&31)==0){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    }
    int big = (since>3000) || (rndi(100)<3);
    int oldtotal;
    nrem=0; nfreed=0;
    if(!big){
      int r=2+rndi(4);
      int cx=rndi(N), cy=rndi(N);
      if(rndi(100)<60){ int tries=0,found=-1; while(tries<30){ int c=rndi(NC); if(occ[c]==-1){found=c;break;} tries++; } if(found>=0){cx=found%N;cy=found/N;} }
      int x0=cx-r<0?0:cx-r, x1=cx+r>=N?N-1:cx+r;
      int y0=cy-r<0?0:cy-r, y1=cy+r>=N?N-1:cy+r;
      int seen[512]; int nseen=0;
      for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){
        int c=y*N+x; int p=occ[c]; if(p<0) continue;
        int dup=0; for(int i=0;i<nseen;i++) if(seen[i]==p){dup=1;break;}
        if(dup) continue; seen[nseen++]=p;
      }
      if(nseen==0) continue;
      for(int i=0;i<nseen;i++){ int p=seen[i]; unplace(p); removed[nrem++]=p; for(int j=0;j<7;j++) freedc[nfreed++]=pc[p][j]; }
      oldtotal=cnt+nrem;
      if(rndi(100)<50) recreate_rand(); else recreate_min();
    } else {
      collect_placed();
      int ktot=nrem;
      nrem=0;
      int k = ktot/6 + rndi(ktot/3+1);
      if(k<1) k=1;
      for(int i=0;i<k;i++){
        int j=i+rndi(ktot-i); int t=placedlist[i];placedlist[i]=placedlist[j];placedlist[j]=t;
      }
      for(int i=0;i<k;i++){ int p=placedlist[i]; unplace(p); removed[nrem++]=p; for(int j=0;j<7;j++) freedc[nfreed++]=pc[p][j]; }
      oldtotal=cnt+nrem;
      recreate_min();
      since=0;
    }
    if(cnt>bestcnt){ save_best(); since=0; }
    int revert = (cnt<oldtotal);
    if(revert && cnt==oldtotal-1 && rndi(100)<4) revert=0;
    if(revert){
      for(int k2=0;k2<nfreed;k2++){ int c=freedc[k2]; int p=occ[c]; if(p>=0) unplace(p); }
      for(int i=0;i<nrem;i++) place(removed[i]);
    }
  }
  fprintf(stderr,"iters=%ld best=%d\n",iter,bestcnt);
  write_sol("/work/best4.txt");
  return 0;
}
