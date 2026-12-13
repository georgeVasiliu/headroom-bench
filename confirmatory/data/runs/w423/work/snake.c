#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define XD 7
#define YD 8
#define ZD 9

static int nbr[N][6];
static int bidx[N];
static int cnt[N];
static int buf[N];
static int head, len;
static int bestlen = 0;
static int bestseq[N];
static unsigned long long rs = 88172645463325252ULL;
static const char *outfile = "best.txt";

static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64() % (unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd64()>>11) * (1.0/9007199254740992.0); }

static inline int atj(int j){ int k=head+j; if(k>=N) k-=N; return buf[k]; }
static inline int posof(int v){ int d = bidx[v]-head; if(d<0) d+=N; return d; }

static void reset(void){ for(int i=0;i<N;i++){ bidx[i]=-1; cnt[i]=0; } head=0; len=0; }

static void add_end(int v){
  int k = head+len; if(k>=N) k-=N;
  buf[k]=v; bidx[v]=k; len++;
  for(int t=0;t<6;t++){ int u=nbr[v][t]; if(bidx[u]<0) cnt[u]++; }
}
static void add_front(int v){
  head--; if(head<0) head+=N;
  buf[head]=v; bidx[v]=head; len++;
  for(int t=0;t<6;t++){ int u=nbr[v][t]; if(bidx[u]<0) cnt[u]++; }
}
static void pop_end(void){
  int k=head+len-1; if(k>=N) k-=N;
  int v=buf[k]; bidx[v]=-1; len--; cnt[v]=0;
  for(int t=0;t<6;t++){ int u=nbr[v][t]; if(bidx[u]<0) cnt[u]--; else cnt[v]++; }
}
static void pop_front(void){
  int v=buf[head]; bidx[v]=-1; head++; if(head>=N) head-=N; len--; cnt[v]=0;
  for(int t=0;t<6;t++){ int u=nbr[v][t]; if(bidx[u]<0) cnt[u]--; else cnt[v]++; }
}

static void revseg(int a,int b){
  while(a<b){
    int ka=head+a; if(ka>=N) ka-=N;
    int kb=head+b; if(kb>=N) kb-=N;
    int va=buf[ka], vb=buf[kb];
    buf[ka]=vb; bidx[vb]=ka;
    buf[kb]=va; bidx[va]=kb;
    a++; b--;
  }
}

/* backbite at the end: only valid if endpoint has exactly 2 path neighbours,
   and the tail-reversal creates no chord.  We only accept if it keeps inducedness. */
static int backbite_end(void){
  if(len<4) return 0;
  int e=atj(len-1), prev=atj(len-2);
  int pn[6], np=0;
  for(int t=0;t<6;t++){ int u=nbr[e][t]; if(bidx[u]>=0) pn[np++]=u; }
  if(np!=2) return 0;
  int v = (pn[0]==prev)? pn[1]:pn[0];
  int i = posof(v);
  if(i>len-3) return 0;
  /* check p_i not adjacent to p_{i+1}? it is, so this move is generally invalid.
     We instead check the chord-free condition explicitly: after reversal the
     path is p_0..p_i, p_{len-1}, p_{len-2}, ..., p_{i+1}.  Chord candidate:
     p_i ~ p_{i+1} (always adjacent) => invalid unless i+1 == len-1.
     So this move is rejected (kept for documentation). */
  (void)i; (void)v;
  return 0;
}

static int ext_end(int randpct){
  int e=atj(len-1);
  int cand[6], sc[6], nc=0;
  for(int t=0;t<6;t++){
    int u=nbr[e][t];
    if(bidx[u]<0 && cnt[u]==1){
      int s=0;
      for(int q=0;q<6;q++){ int w=nbr[u][q]; if(bidx[w]<0 && cnt[w]==0) s++; }
      cand[nc]=u; sc[nc]=s; nc++;
    }
  }
  if(nc==0) return 0;
  int pick;
  if(nc==1) pick=cand[0];
  else if(rndi(100) < randpct) pick=cand[rndi(nc)];
  else {
    int bs=1000; for(int t=0;t<nc;t++) if(sc[t]<bs) bs=sc[t];
    int arr[6], na=0;
    for(int t=0;t<nc;t++) if(sc[t]==bs) arr[na++]=cand[t];
    pick=arr[rndi(na)];
  }
  add_end(pick);
  return 1;
}

static int ext_front(int randpct){
  int e=atj(0);
  int cand[6], sc[6], nc=0;
  for(int t=0;t<6;t++){
    int u=nbr[e][t];
    if(bidx[u]<0 && cnt[u]==1){
      int s=0;
      for(int q=0;q<6;q++){ int w=nbr[u][q]; if(bidx[w]<0 && cnt[w]==0) s++; }
      cand[nc]=u; sc[nc]=s; nc++;
    }
  }
  if(nc==0) return 0;
  int pick;
  if(nc==1) pick=cand[0];
  else if(rndi(100) < randpct) pick=cand[rndi(nc)];
  else {
    int bs=1000; for(int t=0;t<nc;t++) if(sc[t]<bs) bs=sc[t];
    int arr[6], na=0;
    for(int t=0;t<nc;t++) if(sc[t]==bs) arr[na++]=cand[t];
    pick=arr[rndi(na)];
  }
  add_front(pick);
  return 1;
}

static void grow(int randpct){
  for(;;){
    if(rndi(2)==0){
      if(ext_end(randpct)) continue;
      if(ext_front(randpct)) continue;
    } else {
      if(ext_front(randpct)) continue;
      if(ext_end(randpct)) continue;
    }
    break;
  }
}

static void savebest(void){
  FILE *f=fopen(outfile,"w");
  for(int j=0;j<len;j++){
    int v=atj(j);
    int z=v%ZD, y=(v/ZD)%YD, x=v/(ZD*YD);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* saved current path */
static int curseq[N], curlen;
static void save_cur(void){ for(int j=0;j<len;j++) curseq[j]=atj(j); curlen=len; }
static void load_cur(void){
  reset(); for(int j=0;j<curlen;j++) add_end(curseq[j]);
}
static int bestcopy[N];
static void load_best(void){
  reset(); for(int j=0;j<bestlen;j++) add_end(bestcopy[j]);
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rs = strtoull(argv[2],0,10);
  if(argc>3) outfile = argv[3];
  int randpct = (argc>4)? atoi(argv[4]) : 25;
  int TR = (argc>5)? atoi(argv[5]) : 6;

  for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){
    int v=(x*YD+y)*ZD+z;
    int k=0;
    nbr[v][k++]=(((x+1)%XD)*YD+y)*ZD+z;
    nbr[v][k++]=(((x+XD-1)%XD)*YD+y)*ZD+z;
    nbr[v][k++]=(x*YD+(y+1)%YD)*ZD+z;
    nbr[v][k++]=(x*YD+(y+YD-1)%YD)*ZD+z;
    nbr[v][k++]=(x*YD+y)*ZD+(z+1)%ZD;
    nbr[v][k++]=(x*YD+y)*ZD+(z+ZD-1)%ZD;
  }

  clock_t t0=clock();
  bestlen=0;
  /* multi-start greedy */
  for(int it=0; it<400; it++){
    reset(); add_end(rndi(N)); grow(randpct);
    if(len>bestlen){ bestlen=len; for(int j=0;j<len;j++) bestcopy[j]=atj(j); savebest(); }
  }
  save_cur();

  long long iters=0;
  while(1){
    iters++;
    if((iters & 1023)==0){
      if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    }
    if(len>bestlen){ bestlen=len; for(int j=0;j<len;j++) bestcopy[j]=atj(j); savebest(); }
    double r=rndd();
    if(r<0.60){
      int k=1+rndi(TR);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    } else if(r<0.85){
      int k=1+rndi(3);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    } else if(r<0.97){
      /* reload current (no change) -> then just grow, harmless */
    } else {
      load_best();
      int k=1+rndi(3);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    }
    grow(randpct);
    if(len>=curlen){ save_cur(); }
    else { load_cur(); }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  savebest();
  return 0;
}
