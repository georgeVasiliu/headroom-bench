#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int ND; int D[3]; int NV;
int (*nb)[6];
int *used,*cnt,*path,*bestpath;
int freeCount;
int best=0;
long long nodes=0;
double deadline;
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
int randpert=4;
const char*outfile="/work/best.txt";
int *mark,*q; int stamp=0;
long long nodecap=0;
int usebound=1;

int vidx(int c[3]){ int v=0; for(int i=0;i<ND;i++) v=v*D[i]+c[i]; return v; }
void dec(int v,int c[3]){ for(int i=ND-1;i>=0;i--){ c[i]=v%D[i]; v/=D[i]; } }
void init_nb(void){
  for(int v=0;v<NV;v++){ int c[3]; dec(v,c); int k=0;
    for(int i=0;i<ND;i++) for(int d=-1;d<=1;d+=2){
      int cc[3]; cc[0]=c[0];cc[1]=c[1];cc[2]=c[2]; cc[i]=(cc[i]+d+D[i])%D[i]; nb[v][k++]=vidx(cc); }
    for(int j=k;j<6;j++) nb[v][j]=-1; }
}
void save_best(int m){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<m;i++){ int c[3]; dec(bestpath[i],c);
    for(int j=0;j<ND;j++) fprintf(f,"%d%s",c[j], j+1<ND?" ":"\n"); }
  fclose(f);
}
void addv(int w){ used[w]=1; for(int i=0;i<6;i++){int u=nb[w][i]; if(u<0)continue; if(!used[u]){ if(cnt[u]==0) freeCount--; cnt[u]++; }} }
void remv(int w){ used[w]=0; for(int i=0;i<6;i++){int u=nb[w][i]; if(u<0)continue; if(!used[u]){ cnt[u]--; if(cnt[u]==0) freeCount++; }} }

/* limited BFS: is there a candidate u with a free neighbour w whose free-component has >= need vertices? */
int viable(int m,int need){
  int v=path[m-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(u<0)continue; if(!used[u]&&cnt[u]==1) cand[nc++]=u; }
  if(nc==0) return 0;
  if(need<=1) return 1;
  for(int i=0;i<nc;i++){
    int u=cand[i];
    for(int j=0;j<6;j++){ int w=nb[u][j]; if(w<0)continue; if(used[w]||cnt[w]!=0) continue;
      /* BFS from w limited to need */
      stamp++; int head=0,tail=0,cntv=0; q[tail++]=w; mark[w]=stamp;
      while(head<tail){ int x=q[head++]; cntv++; if(cntv>=need) return 1;
        for(int k=0;k<6;k++){ int y=nb[x][k]; if(y<0)continue; if(used[y]||cnt[y]!=0||mark[y]==stamp) continue; mark[y]=stamp; q[tail++]=y; } }
    }
  }
  return 0;
}

unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }

void dfs(int m){
  if((++nodes & 0x3FF)==0){ if(nowt()>deadline) return; }
  if(nodes>nodecap) return;
  if(m>best){ best=m; memcpy(bestpath,path,sizeof(int)*m); save_best(m); }
  if(usebound){ if(m+1+freeCount<=best) return; if(!viable(m,best-m)) return; }
  int v=path[m-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(u<0)continue; if(!used[u]&&cnt[u]==1) cand[nc++]=u; }
  if(nc==0) return;
  int sc[6];
  for(int i=0;i<nc;i++){ int u=cand[i],s=0; for(int j=0;j<6;j++){int w=nb[u][j]; if(w<0)continue; if(!used[w]&&cnt[w]==0) s++;} sc[i]=s; }
  for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1; while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=c;sc[j+1]=s;}
  if(randpert>0) for(int i=nc-1;i>0;i--){ if((int)(rnd()%randpert)==0){ int j=ri(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; } }
  for(int i=0;i<nc;i++){
    int u=cand[i]; addv(u); path[m]=u; dfs(m+1); remv(u);
    if(nodes>nodecap) return; if(nowt()>deadline) return;
  }
}

void reset_state(void){
  memset(used,0,sizeof(int)*NV); memset(cnt,0,sizeof(int)*NV); freeCount=NV;
}
void push(int v){ path[0]=v; used[v]=1; for(int i=0;i<6;i++){int u=nb[v][i]; if(u<0)continue; if(cnt[u]==0) freeCount--; cnt[u]++;} }

int main(int argc,char**argv){
  /* args: d0 d1 d2 tmax seed randpert percap bound ilsfreq */
  D[0]=atoi(argv[1]); D[1]=atoi(argv[2]); D[2]=atoi(argv[3]);
  double tmax=atof(argv[4]);
  rs=(unsigned long long)atoll(argv[5])*2862933555777941757ULL+3037000493ULL;
  randpert=atoi(argv[6]); long long percap=atoll(argv[7]);
  usebound=atoi(argv[8]); int ilsfreq=argc>9?atoi(argv[9]):3;
  ND=0; for(int i=0;i<3;i++) if(D[i]>1) D[ND++]=D[i];
  NV=D[0]*D[1]*D[2];
  nb=malloc(sizeof(int)*6*NV); used=malloc(sizeof(int)*NV); cnt=malloc(sizeof(int)*NV);
  path=malloc(sizeof(int)*NV); bestpath=malloc(sizeof(int)*NV); mark=calloc(NV,sizeof(int)); q=malloc(sizeof(int)*NV);
  init_nb();
  /* load incumbent if present */
  { FILE*f=fopen(outfile,"r"); if(f){ int c[3]; int m=0;
      while(m<NV && fscanf(f,"%d %d %d",&c[0],&c[1],&c[2])==3){ int v=0; for(int i=0;i<ND;i++) v=v*D[i]+c[i]; bestpath[m++]=v; }
      fclose(f); if(m>best) best=m; } }
  fprintf(stderr,"incumbent=%d\n",best);
  deadline=nowt()+tmax;
  int fso[3],nfs=0;
  for(int i=0;i<ND;i++){ int c[3]={0,0,0}; c[i]=1; fso[nfs++]=vidx(c); }
  long long iters=0;
  while(nowt()<deadline){
    iters++;
    reset_state();
    int t=0;
    if(best>6 && (int)(rnd()%ilsfreq)!=0){
      /* ILS: use prefix of best */
      int maxdrop = best-3; if(maxdrop>25) maxdrop=25;
      int drop = 1+ri(maxdrop);
      t = best-drop;
      for(int i=0;i<t;i++){ path[i]=bestpath[i]; used[bestpath[i]]=1; }
      for(int i=0;i<t;i++){ int v=bestpath[i]; for(int j=0;j<6;j++){int u=nb[v][j]; if(u<0)continue; if(!used[u]){ if(cnt[u]==0) freeCount--; cnt[u]++; } } }
    } else {
      int start=0; push(start);
      int fs=fso[ri(nfs)];
      if(used[fs]||cnt[fs]!=1){ continue; }
      addv(fs); path[1]=fs; t=2;
    }
    if(t<1) continue;
    nodecap=nodes+percap;
    dfs(t);
  }
  fprintf(stderr,"FINAL best=%d nodes=%lld iters=%lld\n",best,nodes,iters);
  return 0;
}
