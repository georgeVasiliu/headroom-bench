#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 504
static int nbr[N][6];
static unsigned long long rng_state=88172645463325252ULL;
static inline unsigned long long rnd(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static int cnt[N], inpath[N];
static int buf[2048], s, e, m, head, tail;

static void build_graph(void){
  int D[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z, k=0;
    int c[3]={x,y,z};
    for(int a=0;a<3;a++)for(int d=-1;d<=1;d+=2){
      int cc[3]={c[0],c[1],c[2]};
      cc[a]=(cc[a]+d+D[a])%D[a];
      nbr[v][k++]=(cc[0]*8+cc[1])*9+cc[2];
    }
  }
}

static inline void recenter(void){
  if(s<64||e>1984){
    int len=e-s+1; int ns=(2048-len)/2;
    memmove(buf+ns,buf+s,len*sizeof(int)); s=ns; e=ns+len-1;
  }
}
static inline void push_head(int u){
  recenter();
  s--; buf[s]=u; inpath[u]=1; m++; head=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void push_tail(int u){
  recenter();
  e++; buf[e]=u; inpath[u]=1; m++; tail=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void pop_head(void){
  int v=buf[s]; inpath[v]=0; m--; s++;
  for(int i=0;i<6;i++) cnt[nbr[v][i]]--;
  if(m>0) head=buf[s];
}
static inline void pop_tail(void){
  int v=buf[e]; inpath[v]=0; m--; e--;
  for(int i=0;i<6;i++) cnt[nbr[v][i]]--;
  if(m>0) tail=buf[e];
}

static inline int onward(int u){
  int c=0;
  for(int k=0;k<6;k++){int w=nbr[u][k]; if(!inpath[w]&&cnt[w]==1)c++;}
  return c;
}

/* mode 0: min onward 1: max onward 2: random */
static int extend_end(int ishead,int mode){
  int added=0;
  for(;;){
    int endv = ishead?head:tail;
    int cand[6],nc=0;
    for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1)cand[nc++]=u;}
    if(nc==0)break;
    int pick;
    if(nc==1) pick=cand[0];
    else if(mode==0||mode==1){
      int b = (mode==0)?99:-1, ties[6], c2=0;
      for(int j=0;j<nc;j++){
        int c=onward(cand[j]);
        if(mode==0){ if(c<b){b=c;c2=0;ties[c2++]=cand[j];} else if(c==b) ties[c2++]=cand[j]; }
        else { if(c>b){b=c;c2=0;ties[c2++]=cand[j];} else if(c==b) ties[c2++]=cand[j]; }
      }
      pick=ties[rndint(c2)];
    } else pick=cand[rndint(nc)];
    if(ishead)push_head(pick); else push_tail(pick);
    added++;
  }
  return added;
}

/* ---------- DFS repair ---------- */
static int dfs_budget, dfs_bestlen;
static int dfs_bestbuf[600];
static int dfs_m0;

static void dfs(int ishead){
  if(dfs_budget<=0) return;
  dfs_budget--;
  if(m>dfs_bestlen){ dfs_bestlen=m; memcpy(dfs_bestbuf, buf+s, m*sizeof(int)); }
  int endv = ishead?head:tail;
  int cand[6],ord[6],nc=0;
  for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1)cand[nc++]=u;}
  if(nc==0) return;
  /* order children by onward heuristic (min first), with slight randomisation */
  int key[6];
  for(int j=0;j<nc;j++) key[j]=onward(cand[j])*4 + rndint(4);
  for(int j=0;j<nc;j++) ord[j]=j;
  for(int j=1;j<nc;j++){int t=ord[j],k=j-1; while(k>=0&&key[ord[k]]>key[t]){ord[k+1]=ord[k];k--;} ord[k+1]=t;}
  for(int j=0;j<nc;j++){
    int u=cand[ord[j]];
    if(ishead)push_head(u); else push_tail(u);
    dfs(ishead);
    if(ishead)pop_head(); else pop_tail();
    if(dfs_budget<=0) return;
  }
}

/* run dfs from current end, then adopt best continuation */
static int dfs_repair(int ishead,int budget){
  dfs_budget=budget; dfs_bestlen=m; dfs_m0=m;
  memcpy(dfs_bestbuf,buf+s,m*sizeof(int));
  dfs(ishead);
  int len=dfs_bestlen;
  if(len>m){
    int add=len-m;
    if(ishead){
      while(m>dfs_m0) pop_head();
      for(int i=add-1;i>=0;i--) push_head(dfs_bestbuf[i]);
    } else {
      while(m>dfs_m0) pop_tail();
      for(int i=0;i<add;i++) push_tail(dfs_bestbuf[dfs_m0+i]);
    }
  }
  return len-m;
}

static int best=0;
static int bestseq[600];
static double TL=1.0;
static clock_t t0, lastwrite;

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f)return;
  for(int i=0;i<best;i++){
    int v=bestseq[i];
    int z=v%9; int y=(v/9)%8; int x=v/72;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void clear_state(void){
  memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt);
  s=e=1024; m=0; head=tail=-1;
}
static void init_random(int mode){
  clear_state();
  int v0=rndint(N);
  buf[1024]=v0; inpath[v0]=1; m=1; head=tail=v0; s=e=1024;
  for(int i=0;i<6;i++)cnt[nbr[v0][i]]++;
  for(int r=0;r<4;r++){ extend_end(1,mode); extend_end(0,mode); }
}
static void load_best(void){
  clear_state();
  buf[1024]=bestseq[0]; inpath[bestseq[0]]=1; m=1; head=tail=bestseq[0]; s=e=1024;
  for(int k=0;k<6;k++)cnt[nbr[bestseq[0]][k]]++;
  for(int i=1;i<best;i++) push_tail(bestseq[i]);
}

int main(int argc,char**argv){
  TL = argc>1? atof(argv[1]) : 5.0;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10):12345ULL;
  const char*outfn = argc>3? argv[3] : "/work/best.txt";
  int pdsf = argc>4? atoi(argv[4]) : 20;   /* percent of moves that are DFS repairs */
  int dfsB = argc>5? atoi(argv[5]) : 3000; /* dfs node budget */
  int Kpar = argc>6? atoi(argv[6]) : 12; int STALL = argc>8? atoi(argv[8]) : 30000; int UBP = argc>9? atoi(argv[9]) : 50;
  double T = argc>7? atof(argv[7]) : 0.7;
  build_graph();
  rng_state = seed*6364136223846793005ULL+1442695040888963407ULL;
  if(!rng_state) rng_state=1;
  t0=clock(); lastwrite=t0;
  long long iters=0;

  for(;;){
    int usebest = (best>0) && (rndint(100)<UBP);
    if(usebest) load_best(); else init_random(rndint(3));
    if(m>best){best=m;memcpy(bestseq,buf+s,m*sizeof(int));save_best(outfn);}
    int runbest=m; int stall=0;
    while(stall<STALL){
      if(((iters++)&63)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>TL) goto done;
      }
      int mb=m;
      int ishead=rndint(2);
      int k;
      int dodfs = (rndint(100)<pdsf);
      if(dodfs) k=1+rndint(4);
      else {
        unsigned long long r=rnd();
        if((r&1023)<150) k=1+rndint(50); else k=1+rndint(Kpar);
      }
      if(k>m-1)k=m-1;
      if(k<1)k=1;
      int saved[64];
      for(int i=0;i<k;i++){ saved[i]= ishead?buf[s]:buf[e]; if(ishead)pop_head(); else pop_tail(); }
      int g;
      if(dodfs) g=dfs_repair(ishead, dfsB);
      else g=extend_end(ishead, rndint(3));
      /* always try the other end too */
      extend_end(ishead^1, rndint(3));
      if(m<mb){
        double p = exp((double)(m-mb)/T);
        int acc = rndd() < p;
        if(!acc){
          while(m>mb-k){ if(ishead)pop_head(); else pop_tail(); }
          for(int i=k-1;i>=0;i--){ if(ishead)push_head(saved[i]); else push_tail(saved[i]); }
          stall++;
          continue;
        }
      }
      if(m>runbest){runbest=m;stall=0;} else stall++;
      if(m>best){
        best=m; memcpy(bestseq,buf+s,m*sizeof(int));
        clock_t now=clock();
        if(now-lastwrite > CLOCKS_PER_SEC/5){ save_best(outfn); lastwrite=now; }
        fprintf(stderr,"iter %lld best %d\n",iters,best);
      }
    }
  }
done:
  save_best(outfn);
  fprintf(stderr,"DONE best=%d iters=%lld\n",best,iters);
  return 0;
}
