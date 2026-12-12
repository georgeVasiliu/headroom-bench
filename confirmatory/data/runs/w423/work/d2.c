#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N2 56
static int nbr2[N2][4];
static inline uint64_t BIT(int i){ return 1ULL<<i; }
static const uint64_t FULL = (1ULL<<56)-1;

static unsigned long long rs = 12345678901234567ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

/* is the induced subgraph on mask m a path graph?  returns 1 and endpoints */
static int is_path(uint64_t m,int *ea,int *eb){
  int n=__builtin_popcountll(m);
  if(n==0) return 0;
  int ends=0,a=-1,b=-1;
  for(int i=0;i<N2;i++) if((m>>i)&1){
    int d=0;
    for(int k=0;k<4;k++){ int u=nbr2[i][k]; if((m>>u)&1) d++; }
    if(d>2) return 0;
    if(d==0 && n>1) return 0;
    if(d==1){ if(ends==0) a=i; else b=i; ends++; }
  }
  if(n==1){ *ea=*eb=a; return 1; }
  if(ends!=2) return 0;
  int vis[N2]; memset(vis,0,sizeof vis);
  int st[N2],sp=0; st[sp++]=a; vis[a]=1; int cnt=0;
  while(sp){ int v=st[--sp]; cnt++;
    for(int k=0;k<4;k++){ int u=nbr2[v][k]; if(((m>>u)&1)&&!vis[u]){ vis[u]=1; st[sp++]=u; } } }
  if(cnt!=n) return 0;
  *ea=a; *eb=b; return 1;
}

/* path order of a path graph */
static int order_of(uint64_t m,int start,int *out){
  int n=0; int cur=start,prev=-1;
  while(1){ out[n++]=cur;
    int nxt=-1;
    for(int k=0;k<4;k++){ int u=nbr2[cur][k]; if(((m>>u)&1)&&u!=prev){ nxt=u; break; } }
    if(nxt<0) break;
    prev=cur; cur=nxt;
    if(n>60) break;
  }
  return n;
}

/* ---------- 2D snake local search ---------- */
static uint64_t bufmask;   /* current set */
static int path2[N2], plen;
static int pos2[N2]; static int cnt2[N2];

static void s2_reset(void){ bufmask=0; plen=0; for(int i=0;i<N2;i++){ pos2[i]=-1; cnt2[i]=0; } }
static void s2_add(int v){ path2[plen++]=v; pos2[v]=v; bufmask|=BIT(v);
  for(int k=0;k<4;k++){ int u=nbr2[v][k]; if(pos2[u]<0) cnt2[u]++; } }
static void s2_pop(void){ int v=path2[--plen]; pos2[v]=-1; bufmask&=~BIT(v); cnt2[v]=0;
  for(int k=0;k<4;k++){ int u=nbr2[v][k]; if(pos2[u]<0) cnt2[u]--; else cnt2[v]++; } }

static int s2_ext(int endidx,int randpct){
  int e=path2[endidx];
  int cand[4],sc[4],nc=0;
  for(int k=0;k<4;k++){ int u=nbr2[e][k];
    if(pos2[u]<0 && cnt2[u]==1){
      int s=0; for(int q=0;q<4;q++){ int w=nbr2[u][q]; if(pos2[w]<0 && cnt2[w]==0) s++; }
      cand[nc]=u; sc[nc]=s; nc++; } }
  if(nc==0) return 0;
  int pick;
  if(nc==1||rndi(100)<randpct) pick=cand[rndi(nc)];
  else { int bs=99; for(int t=0;t<nc;t++) if(sc[t]<bs) bs=sc[t];
    int arr[4],na=0; for(int t=0;t<nc;t++) if(sc[t]==bs) arr[na++]=cand[t];
    pick=arr[rndi(na)]; }
  if(endidx==0){ /* prepend: shift */
    for(int i=plen;i>0;i--) path2[i]=path2[i-1];
    path2[0]=pick; plen++; pos2[pick]=pick; bufmask|=BIT(pick);
    for(int k=0;k<4;k++){ int u=nbr2[pick][k]; if(pos2[u]<0) cnt2[u]++; }
  } else s2_add(pick);
  return 1;
}
static void s2_grow(int randpct){
  for(;;){ if(!s2_ext(plen-1,randpct) && !s2_ext(0,randpct)) break; }
}
static int s2_len(void){ return plen; }

/* collect best masks */
#define MAXC 400000
static uint64_t coll[MAXC]; static int colln=0;
static int maxlen2=0;
static uint64_t bestmasks[MAXC]; static int nbestmask=0;

static void consider(void){
  if(plen>maxlen2){ maxlen2=plen; nbestmask=0; }
  if(plen==maxlen2 && nbestmask<MAXC) bestmasks[nbestmask++]=bufmask;
  if(plen>=27 && colln<MAXC) coll[colln++]=bufmask;
}

/* ---------- chain search ---------- */
static uint64_t chain[10]; static int chainn=0;
static uint64_t bestchain[10]; static int bestchainn=0, besttotal=0;
static long chainnodes=0, chainbudget=0;

static void chain_dfs(int depth,int inpt,uint64_t S,int total){
  if(total>besttotal){ besttotal=total; bestchainn=depth; memcpy(bestchain,chain,depth*sizeof(uint64_t)); }
  if(depth>=9) return;
  if(chainbudget && ++chainnodes>chainbudget) return;
  int e1,e2;
  if(!is_path(S,&e1,&e2)) return;
  int outs[2]={e1,e2};
  for(int t=0;t<2;t++){
    int o=outs[t];
    if(depth>0 && o==inpt) continue;
    uint64_t comp = (~S)&FULL;
    uint64_t T = comp|BIT(o);
    int a,b;
    /* try removing 0,1,2,3 vertices from comp to make a path */
    int found=0; uint64_t foundT=0; int foundsz=-1;
    if(is_path(T,&a,&b) && (a==o||b==o)){ found=1; foundT=T; }
    if(!found){
      uint64_t cl[56]; int cn=0;
      for(int i=0;i<N2;i++) if((comp>>i)&1) cl[cn++]=BIT(i);
      for(int i=0;i<cn && !found;i++){
        uint64_t T1=T&~cl[i];
        if(is_path(T1,&a,&b)&&(a==o||b==o)){ found=1; foundT=T1; }
      }
      for(int i=0;i<cn && !found;i++) for(int j=i+1;j<cn && !found;j++){
        uint64_t T1=T&~(cl[i]|cl[j]);
        if(is_path(T1,&a,&b)&&(a==o||b==o)){ found=1; foundT=T1; }
      }
      for(int i=0;i<cn && !found;i++) for(int j=i+1;j<cn && !found;j++) for(int q=j+1;q<cn && !found;q++){
        uint64_t T1=T&~(cl[i]|cl[j]|cl[q]);
        if(is_path(T1,&a,&b)&&(a==o||b==o)){ found=1; foundT=T1; }
      }
    }
    if(found){
      chain[depth]=foundT;
      chain_dfs(depth+1,o,foundT,total+__builtin_popcountll(foundT));
    }
  }
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  int randpct = argc>3? atoi(argv[3]):25;
  int TR = argc>4? atoi(argv[4]):6;

  for(int x=0;x<7;x++)for(int y=0;y<8;y++){
    int v=x*8+y; int k=0;
    nbr2[v][k++]=((x+1)%7)*8+y;
    nbr2[v][k++]=((x+6)%7)*8+y;
    nbr2[v][k++]=x*8+(y+1)%8;
    nbr2[v][k++]=x*8+(y+7)%8;
  }
  clock_t t0=clock();
  /* phase1: find max 2D snake */
  s2_reset(); s2_add(rndi(N2)); s2_grow(randpct);
  int curlen2=plen; uint64_t curmask=bufmask;
  int curpath[N2]; memcpy(curpath,path2,sizeof(int)*plen);
  long long it=0;
  while(1){
    it++;
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC > tlim*0.35) break;
    if(plen>maxlen2){ maxlen2=plen; nbestmask=0; }
    if(plen==maxlen2 && nbestmask<MAXC) bestmasks[nbestmask++]=bufmask;
    int k=1+rndi(TR); if(k>plen-1) k=plen-1;
    for(int i=0;i<k;i++) s2_pop();
    s2_grow(randpct);
    if(plen>=curlen2){ curlen2=plen; memcpy(curpath,path2,sizeof(int)*plen); curmask=bufmask; }
    else { s2_reset(); for(int i=0;i<curlen2;i++) s2_add(curpath[i]); }
  }
  fprintf(stderr,"2D maxlen=%d (collected %d)\n",maxlen2,nbestmask);
  /* phase2: chain search from random max snakes */
  long long tries=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    tries++;
    uint64_t S = bestmasks[rndi(nbestmask>0?nbestmask:1)];
    if(!S) break;
    chain[0]=S;
    chain_dfs(0,-1,S,__builtin_popcountll(S));
    if((tries&1023)==0 && besttotal>=200) break;
  }
  fprintf(stderr,"tries=%lld besttotal=%d chainn=%d\n",tries,besttotal,bestchainn);
  /* output the chain */
  FILE*f=fopen("chain.txt","w");
  fprintf(f,"%d\n",bestchainn);
  int total=0;
  for(int d=0;d<bestchainn;d++){
    int a,b; is_path(bestchain[d],&a,&b);
    int ord[N2]; int n=order_of(bestchain[d],a,ord);
    fprintf(f,"%d %d %d",n,a,b);
    for(int i=0;i<n;i++) fprintf(f," %d",ord[i]);
    fprintf(f,"\n");
    total+=n;
  }
  fclose(f);
  fprintf(stderr,"total=%d\n",total);
  return 0;
}
