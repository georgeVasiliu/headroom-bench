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

static void savebest(void){
  FILE *f=fopen(outfile,"w");
  for(int j=0;j<len;j++){
    int v=atj(j);
    int z=v%ZD, y=(v/ZD)%YD, x=v/(ZD*YD);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static int curseq[N], curlen;
static void save_cur(void){ for(int j=0;j<len;j++) curseq[j]=atj(j); curlen=len; }
static void load_cur(void){ reset(); for(int j=0;j<curlen;j++) add_end(curseq[j]); }
static int bestcopy[N];
static void load_best(void){ reset(); for(int j=0;j<bestlen;j++) add_end(bestcopy[j]); }
static void load_seq(int *s,int n){ reset(); for(int j=0;j<n;j++) add_end(s[j]); }

/* ---------- limited backtracking DFS extension ---------- */
static long budget;
static int foundlen; static int foundseq[N];

static void dfs_extend(void){
  if(len > foundlen){ foundlen=len; for(int j=0;j<len;j++) foundseq[j]=atj(j); }
  if(budget <= 0) return;
  int cu[12], cs[12], cf[12], nc=0;
  {
    int e=atj(len-1);
    for(int t=0;t<6;t++){ int u=nbr[e][t];
      if(bidx[u]<0 && cnt[u]==1){
        int s=0; for(int q=0;q<6;q++){ int w=nbr[u][q]; if(bidx[w]<0 && cnt[w]==0) s++; }
        cu[nc]=u; cs[nc]=s; cf[nc]=0; nc++;
      } }
  }
  {
    int e=atj(0);
    for(int t=0;t<6;t++){ int u=nbr[e][t];
      if(bidx[u]<0 && cnt[u]==1){
        int s=0; for(int q=0;q<6;q++){ int w=nbr[u][q]; if(bidx[w]<0 && cnt[w]==0) s++; }
        cu[nc]=u; cs[nc]=s; cf[nc]=1; nc++;
      } }
  }
  if(nc==0) return;
  for(int i=1;i<nc;i++){ int a=cu[i],b=cs[i],c=cf[i],j=i-1;
    while(j>=0 && cs[j]>b){ cu[j+1]=cu[j]; cs[j+1]=cs[j]; cf[j+1]=cf[j]; j--; }
    cu[j+1]=a; cs[j+1]=b; cf[j+1]=c; }
  for(int i=0;i<nc;i++){
    if(budget<=0) return;
    budget--;
    if(cf[i]) add_front(cu[i]); else add_end(cu[i]);
    dfs_extend();
    if(cf[i]) pop_front(); else pop_end();
  }
}

static void grow_greedy(int randpct){
  for(;;){
    int moved=0;
    int e=atj(len-1);
    int cand[6], sc[6], nc=0;
    for(int t=0;t<6;t++){ int u=nbr[e][t];
      if(bidx[u]<0 && cnt[u]==1){
        int s=0; for(int q=0;q<6;q++){ int w=nbr[u][q]; if(bidx[w]<0 && cnt[w]==0) s++; }
        cand[nc]=u; sc[nc]=s; nc++; } }
    if(nc>0){
      int pick;
      if(nc==1||rndi(100)<randpct) pick=cand[rndi(nc)];
      else { int bs=1000; for(int t=0;t<nc;t++) if(sc[t]<bs) bs=sc[t];
             int arr[6],na=0; for(int t=0;t<nc;t++) if(sc[t]==bs) arr[na++]=cand[t];
             pick=arr[rndi(na)]; }
      add_end(pick); moved=1;
    }
    if(!moved) break;
  }
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rs = strtoull(argv[2],0,10);
  if(argc>3) outfile = argv[3];
  int randpct = (argc>4)? atoi(argv[4]) : 25;
  int TR = (argc>5)? atoi(argv[5]) : 12;
  long B = (argc>6)? atol(argv[6]) : 200;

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
  for(int it=0; it<300; it++){
    reset(); add_end(rndi(N)); grow_greedy(randpct);
    if(len>bestlen){ bestlen=len; for(int j=0;j<len;j++) bestcopy[j]=atj(j); savebest(); }
  }
  save_cur();

  long long iters=0;
  while(1){
    iters++;
    if((iters & 255)==0){
      if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    }
    if(len>bestlen){ bestlen=len; for(int j=0;j<len;j++) bestcopy[j]=atj(j); savebest(); }
    double r=rndd();
    if(r<0.70){
      int k=1+rndi(TR);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    } else if(r<0.90){
      int k=1+rndi(3);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    } else {
      load_best();
      int k=1+rndi(TR);
      if(k>len-1) k=len-1;
      for(int i=0;i<k;i++){ if(rndi(2)) pop_end(); else pop_front(); }
    }
    budget=B; foundlen=0;
    dfs_extend();
    if(foundlen>=curlen){ load_seq(foundseq,foundlen); save_cur(); }
    else { load_cur(); }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  savebest();
  return 0;
}
