#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 47
#define NC (N*N)
#define MAXP 40000
#define MAXC 6000

static int np=0;
static int pc[MAXP][7];
static int cs_off[NC+1];
static int *cs_list;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int ns=0;

static void normshape(int s[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
    if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){
      int t0=s[i][0],t1=s[i][1]; s[i][0]=s[j][0]; s[i][1]=s[j][1]; s[j][0]=t0; s[j][1]=t1;
    }
  }
}
static int same(int a[7][2],int b[7][2]){
  for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
  return 1;
}
static void addshape(int s[7][2]){
  int t[7][2]; memcpy(t,s,sizeof(t)); normshape(t);
  for(int i=0;i<ns;i++) if(same(shapes[i],t)) return;
  memcpy(shapes[ns],t,sizeof(t)); ns++;
}
static void genshapes(void){
  int cur[7][2], refl[7][2];
  memcpy(cur,base,sizeof(cur));
  for(int r=0;r<4;r++){
    int nx[7][2];
    for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
    memcpy(cur,nx,sizeof(cur));
    addshape(cur);
    for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
    addshape(refl);
  }
}

static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t rnd64(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndi(int n){ return (int)(rnd64()%(uint64_t)n); }

static int occ[NC];
static int dead[NC];
static int freeCnt[NC];
static int blocked[MAXP];
static int placed[MAXP]; /* list of placed placement ids */
static int nplaced=0;
static int pocc[MAXP];
static int cellpiece[NC];

static void place_p(int p){
  for(int i=0;i<7;i++) occ[pc[p][i]]=1;
  for(int i=0;i<7;i++){
    int c=pc[p][i];
    for(int k=cs_off[c];k<cs_off[c+1];k++){
      int q=cs_list[k];
      if(blocked[q]==0){ blocked[q]=1; for(int j=0;j<7;j++) freeCnt[pc[q][j]]--; }
      else blocked[q]++;
    }
  }
  pocc[p]=1; placed[nplaced++]=p;
  for(int i=0;i<7;i++) cellpiece[pc[p][i]]=p;
}
static void unplace_p(int p){
  for(int i=0;i<7;i++){
    int c=pc[p][i];
    for(int k=cs_off[c];k<cs_off[c+1];k++){
      int q=cs_list[k];
      blocked[q]--;
      if(blocked[q]==0){ for(int j=0;j<7;j++) freeCnt[pc[q][j]]++; }
    }
  }
  for(int i=0;i<7;i++) occ[pc[p][i]]=0;
  pocc[p]=0;
  for(int i=0;i<7;i++) cellpiece[pc[p][i]]=-1;
  for(int i=nplaced-1;i>=0;i--) if(placed[i]==p){ placed[i]=placed[nplaced-1]; nplaced--; break; }
}

static int bestcount=0;
static int bestlist[MAXP];
static int bestids[MAXP]; static int nbestids=0;
static void savebest(const char*fn){
  nbestids=nplaced; memcpy(bestids,placed,sizeof(int)*nplaced);
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nplaced;i++){
    int p=placed[i];
    for(int j=0;j<7;j++){ fprintf(f,"%d %d",pc[p][j]%N,pc[p][j]/N); if(j<6) fputc(' ',f); }
    fputc('\n',f);
  }
  fclose(f);
}

/* ---------- greedy fill ---------- */
static void resetstate(void){
  memset(occ,0,sizeof(int)*NC);
  memset(dead,0,sizeof(int)*NC);
  memset(pocc,0,sizeof(int)*MAXP);
  for(int c=0;c<NC;c++){ cellpiece[c]=-1; freeCnt[c]=cs_off[c+1]-cs_off[c]; }
  memset(blocked,0,sizeof(int)*np);
  nplaced=0;
}
static void greedy(void){
  while(1){
    int bestc=-1,bv=1<<30;
    int off=rndi(NC);
    for(int t=0;t<NC;t++){
      int c=off+t; if(c>=NC) c-=NC;
      if(occ[c]||dead[c]) continue;
      int v=freeCnt[c];
      if(v<bv){ bv=v; bestc=c; if(v==0) break; }
    }
    if(bestc<0) break;
    if(bv==0){ dead[bestc]=1; continue; }
    int m=0; static int cd[MAXC];
    for(int k=cs_off[bestc];k<cs_off[bestc+1];k++){
      int q=cs_list[k];
      if(blocked[q]==0) cd[m++]=q;
    }
    if(m==0){ dead[bestc]=1; continue; }
    place_p(cd[rndi(m)]);
  }
}

/* ---------- region LNS ---------- */
static int stamp[MAXP]; static int cstamp=0;
static int cnd[MAXC]; static uint64_t cm[MAXC];
static int lstart[65]; static int llist[48000];
static int loccell[64];
static uint64_t rmask;
static int ncell_loc;

static int bestl; static int beststack[32]; static int bestn;
static int stk[32]; static int stkn;
static long long nodelimit; static long long nodes;
static int cblk[MAXC];
static int cfree[64];

static void radd(int j){
  uint64_t m=cm[j];
  while(m){ int i=__builtin_ctzll(m); m&=m-1;
    for(int k=lstart[i];k<lstart[i+1];k++){ int q=llist[k];
      if(cblk[q]==0){ cblk[q]=1; uint64_t m2=cm[q]; while(m2){ int i2=__builtin_ctzll(m2); m2&=m2-1; cfree[i2]--; } }
      else cblk[q]++;
    }
  }
}
static void rdel(int j){
  uint64_t m=cm[j];
  while(m){ int i=__builtin_ctzll(m); m&=m-1;
    for(int k=lstart[i];k<lstart[i+1];k++){ int q=llist[k];
      cblk[q]--;
      if(cblk[q]==0){ uint64_t m2=cm[q]; while(m2){ int i2=__builtin_ctzll(m2); m2&=m2-1; cfree[i2]++; } }
    }
  }
}

static void rdfs(uint64_t occm,int cnt){
  nodes++;
  if(cnt>bestl){ bestl=cnt; bestn=stkn; memcpy(beststack,stk,sizeof(int)*stkn); }
  if(nodes>nodelimit) return;
  uint64_t freec = rmask & ~occm;
  int rem = __builtin_popcountll(freec);
  if(cnt + rem/7 <= bestl) return;
  int bc=-1,bv=1<<30;
  uint64_t f=freec;
  while(f){
    int i=__builtin_ctzll(f); f&=f-1;
    int v=cfree[i];
    if(v<bv){ bv=v; bc=i; if(v==0) break; }
  }
  if(bc<0) return;
  if(bv==0){ rdfs(occm | (1ULL<<bc), cnt); return; }
  for(int k=lstart[bc];k<lstart[bc+1];k++){
    int j=llist[k];
    if(cblk[j]) continue;
    if(cm[j]&occm) continue;
    radd(j);
    stk[stkn++]=j;
    rdfs(occm|cm[j], cnt+1);
    stkn--;
    rdel(j);
    if(nodes>nodelimit) return;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  int seed = argc>2?atoi(argv[2]):1;
  rngstate = 88172645463325252ULL ^ (uint64_t)(seed*2654435761u+1);
  genshapes();
  for(int s=0;s<ns;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1]; }
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      for(int i=0;i<7;i++) pc[np][i]=(shapes[s][i][1]+dy)*N + (shapes[s][i][0]+dx);
      np++;
    }
  }
  for(int c=0;c<NC;c++) cellpiece[c]=-1;
  memset(cs_off,0,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cs_off[pc[p][i]+1]++;
  for(int c=0;c<NC;c++) cs_off[c+1]+=cs_off[c];
  cs_list=malloc(sizeof(int)*cs_off[NC]);
  int *fill=malloc(sizeof(int)*NC);
  memcpy(fill,cs_off,sizeof(int)*NC);
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cs_list[fill[pc[p][i]]++]=p;
  free(fill);
  for(int c=0;c<NC;c++) freeCnt[c]=cs_off[c+1]-cs_off[c];

  nodelimit=60;
  clock_t t0=clock();
  int phase1=(int)(tlimit*1.0*CLOCKS_PER_SEC);
  long long restarts=0;
  while((double)(clock()-t0)<phase1){
    resetstate();
    greedy();
    restarts++;
    if(nplaced>bestcount){ bestcount=nplaced; savebest("/work/best.txt"); fprintf(stderr,"restart %lld: %d\n",restarts,bestcount); }
  }
  /* load best packing */
  static int bestids[MAXP]; int nbest=0;
  { FILE*f=fopen("/work/best.txt","r"); char line[512]; bestcount=0;
    while(fgets(line,sizeof(line),f)) bestcount++;
    fclose(f); }
  /* re-run greedy until we hit bestcount? simpler: store ids during save */
  fprintf(stderr,"restarts=%lld best=%d\n",restarts,bestcount);
  long long iters=0, impr=0;
  resetstate();
  for(int i=0;i<nbestids;i++) place_p(bestids[i]);
  fprintf(stderr,"loaded %d\n",nplaced);
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    int c=-1;
    for(int tries=0;tries<40;tries++){
      int x=rndi(N), y=rndi(N);
      if(!occ[y*N+x]){ c=y*N+x; break; }
    }
    if(c<0) continue;
    int cx=c%N, cy=c/N;
    static const int shp[8][2]={{6,6},{7,7},{6,7},{7,6},{5,8},{8,5},{7,8},{8,7}};
    int shape=rndi(8);
    int rw=shp[shape][0], rh=shp[shape][1];
    if(rndi(2)){ int t=rw; rw=rh; rh=t; }
    int x0=cx-rndi(rw); int y0=cy-rndi(rh);
    if(x0<0)x0=0; if(y0<0)y0=0;
    if(x0+rw>N)x0=N-rw; if(y0+rh>N)y0=N-rh;
    int x1=x0+rw-1, y1=y0+rh-1;
    int removed[128], nrem=0;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
      int cc=y*N+x;
      if(!occ[cc]) continue;
      int p=cellpiece[cc];
      int dup=0; for(int q=0;q<nrem;q++) if(removed[q]==p) dup=1;
      if(!dup) removed[nrem++]=p;
    }
    if(nrem==0||nrem>20) continue;
    for(int i=0;i<nrem;i++) unplace_p(removed[i]);
    cstamp++;
    int ncand=0;
    ncell_loc=0;
    rmask=0;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
      loccell[ncell_loc]=y*N+x;
      rmask |= 1ULL<<ncell_loc;
      ncell_loc++;
    }
    for(int i=0;i<ncell_loc;i++){
      int cc=loccell[i];
      for(int k=cs_off[cc];k<cs_off[cc+1];k++){
        int q=cs_list[k];
        if(stamp[q]==cstamp) continue;
        stamp[q]=cstamp;
        int ok=1;
        for(int jj=0;jj<7;jj++) if(occ[pc[q][jj]]){ok=0;break;}
        if(!ok) continue;
        uint64_t m=0;
        for(int jj=0;jj<7;jj++){
          int qx=pc[q][jj]%N, qy=pc[q][jj]/N;
          if(qx<x0||qx>x1||qy<y0||qy>y1){ ok=0; break; }
          m |= 1ULL<<((qy-y0)*rw + (qx-x0));
        }
        if(!ok) continue;
        if(ncand>=MAXC) break;
        cm[ncand]=m; cnd[ncand]=q; ncand++;
      }
    }
    for(int i=0;i<=ncell_loc;i++) lstart[i]=0;
    for(int jj=0;jj<ncand;jj++){ uint64_t m=cm[jj]; while(m){ int i=__builtin_ctzll(m); m&=m-1; lstart[i+1]++; } }
    for(int i=0;i<ncell_loc;i++) lstart[i+1]+=lstart[i];
    { int *fp=malloc(sizeof(int)*ncell_loc); memcpy(fp,lstart,sizeof(int)*ncell_loc);
      for(int jj=0;jj<ncand;jj++){ uint64_t m=cm[jj]; while(m){ int i=__builtin_ctzll(m); m&=m-1; llist[fp[i]++]=jj; } }
      free(fp); }
    for(int i=0;i<ncand;i++) cblk[i]=0;
    for(int i=0;i<ncell_loc;i++) cfree[i]=lstart[i+1]-lstart[i];
    bestl=0; bestn=0; stkn=0; nodes=0;
    rdfs(0,0);
    if(bestl>=nrem){
      for(int i=0;i<bestn;i++) place_p(cnd[beststack[i]]);
      iters++;
      if(nplaced>bestcount){ bestcount=nplaced; savebest("/work/best.txt"); impr++; fprintf(stderr,"improve %d at %.1fs it=%lld\n",bestcount,(double)(clock()-t0)/CLOCKS_PER_SEC,iters); }
    } else {
      for(int i=0;i<nrem;i++) place_p(removed[i]);
    }
  }
  fprintf(stderr,"final best=%d iters=%lld impr=%lld\n",bestcount,iters,impr);
  savebest("/work/best.txt");
  return 0;
}
