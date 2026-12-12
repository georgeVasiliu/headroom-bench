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
  recenter(); s--; buf[s]=u; inpath[u]=1; m++; head=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void push_tail(int u){
  recenter(); e++; buf[e]=u; inpath[u]=1; m++; tail=u;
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
      int b=(mode==0)?99:-1, ties[6], c2=0;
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
static int dfs_budget, dfs_bestlen, dfs_m0;
static int dfs_bestbuf[600];
static void dfs(int ishead){
  if(dfs_budget<=0) return;
  dfs_budget--;
  if(m>dfs_bestlen){ dfs_bestlen=m; memcpy(dfs_bestbuf, buf+s, m*sizeof(int)); }
  int endv = ishead?head:tail;
  int cand[6],ord[6],key[6],nc=0;
  for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1)cand[nc++]=u;}
  if(nc==0) return;
  for(int j=0;j<nc;j++){ key[j]=onward(cand[j])*4+rndint(4); ord[j]=j; }
  for(int j=1;j<nc;j++){int t=ord[j],k=j-1; while(k>=0&&key[ord[k]]>key[t]){ord[k+1]=ord[k];k--;} ord[k+1]=t;}
  for(int j=0;j<nc;j++){
    int u=cand[ord[j]];
    if(ishead)push_head(u); else push_tail(u);
    dfs(ishead);
    if(ishead)pop_head(); else pop_tail();
    if(dfs_budget<=0) return;
  }
}
static int dfs_repair(int ishead,int budget){
  dfs_budget=budget; dfs_bestlen=m; dfs_m0=m;
  memcpy(dfs_bestbuf,buf+s,m*sizeof(int));
  dfs(ishead);
  int g=0;
  if(dfs_bestlen>m){
    int add=dfs_bestlen-m;
    while(m>dfs_m0){ if(ishead)pop_head(); else pop_tail(); }
    if(ishead) for(int i=add-1;i>=0;i--) push_head(dfs_bestbuf[i]);
    else for(int i=0;i<add;i++) push_tail(dfs_bestbuf[dfs_m0+i]);
    g=add;
  }
  return g;
}

/* ---------- validity check ---------- */
static int validate(const int*seq,int len){
  static int seen[N];
  memset(seen,0,sizeof seen);
  for(int i=0;i<len;i++){ if(seq[i]<0||seq[i]>=N) return 0; if(seen[seq[i]]) return 0; seen[seq[i]]=1; }
  for(int i=0;i+1<len;i++){
    int ok=0; for(int k=0;k<6;k++) if(nbr[seq[i]][k]==seq[i+1]) ok=1;
    if(!ok) return 0;
  }
  for(int i=0;i<len;i++)for(int j=i+2;j<len;j++){
    for(int k=0;k<6;k++) if(nbr[seq[i]][k]==seq[j]) return 0;
  }
  return 1;
}

static int best=0;
static int bestseq[600];
static double TL=1.0;
static clock_t t0,lastwrite;
static const char*outfn="/work/solution.txt";
static void save_best(void){
  if(best<=0) return;
  if(!validate(bestseq,best)){ fprintf(stderr,"VALIDATION FAILED len=%d\n",best); return; }
  char tmp[512]; snprintf(tmp,sizeof tmp,"%s.tmp",outfn);
  FILE*f=fopen(tmp,"w"); if(!f)return;
  for(int i=0;i<best;i++){int v=bestseq[i];int z=v%9,y=(v/9)%8,x=v/72;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  rename(tmp,outfn);
}
static void clear_state(void){ memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt); s=e=1024; m=0; head=tail=-1; }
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
  if(argc>3) outfn = argv[3];
  int pdsf = argc>4? atoi(argv[4]) : 20;
  int dfsB = argc>5? atoi(argv[5]) : 3000;
  int Kpar = argc>6? atoi(argv[6]) : 12;
  double T = argc>7? atof(argv[7]) : 0.3;
  int STALL = argc>8? atoi(argv[8]) : 3000;
  int UBP = argc>9? atoi(argv[9]) : 50;
  build_graph();
  rng_state = seed*6364136223846793005ULL+1442695040888963407ULL;
  if(!rng_state) rng_state=1;
  t0=clock(); lastwrite=t0;
  /* seed with best of several greedy constructions */
  for(int t=0;t<12;t++){
    init_random(rndint(3));
    if(m>best && validate(buf+s,m)){ best=m; memcpy(bestseq,buf+s,m*sizeof(int)); }
  }
  save_best();
  long long iters=0;
  for(;;){
    int usebest = (best>0) && (rndint(100)<UBP);
    if(usebest) load_best(); else init_random(rndint(3));
    int runbest=m, stall=0;
    while(stall<STALL){
      if(((iters++)&63)==0){
        if((double)(clock()-t0)/CLOCKS_PER_SEC>TL) goto done;
      }
      int mb=m;
      int ishead=rndint(2);
      int dodfs=(rndint(100)<pdsf);
      int k;
      if(dodfs) k=1+rndint(4);
      else { unsigned long long r=rnd(); if((r&1023)<150) k=1+rndint(50); else k=1+rndint(Kpar); }
      if(m>2 && k>m-2) k=m-2;
      if(k<1) k=1;
      int saved[64];
      for(int i=0;i<k;i++){ saved[i]= ishead?buf[s]:buf[e]; if(ishead)pop_head(); else pop_tail(); }
      int g1 = dodfs? dfs_repair(ishead,dfsB) : extend_end(ishead,rndint(3));
      int mm=m;
      extend_end(ishead^1,rndint(3));
      int g2=m-mm;
      if(m<mb){
        if(rndd() >= exp((double)(m-mb)/T)){
          for(int i=0;i<g2;i++){ if(ishead)pop_tail(); else pop_head(); }
          for(int i=0;i<g1;i++){ if(ishead)pop_head(); else pop_tail(); }
          for(int i=k-1;i>=0;i--){ if(ishead)push_head(saved[i]); else push_tail(saved[i]); }
          stall++; continue;
        }
      }
      if(m>runbest){runbest=m;stall=0;} else stall++;
      if(m>best){
        if(validate(buf+s,m)){
          best=m; memcpy(bestseq,buf+s,m*sizeof(int));
          clock_t now=clock();
          if(now-lastwrite > CLOCKS_PER_SEC/5){ save_best(); lastwrite=now; }
        } else { fprintf(stderr,"INVALID STATE len=%d iters=%lld\n",m,iters); return 2; }
      }
    }
  }
done:
  save_best();
  fprintf(stderr,"DONE best=%d iters=%lld\n",best,iters);
  return 0;
}
