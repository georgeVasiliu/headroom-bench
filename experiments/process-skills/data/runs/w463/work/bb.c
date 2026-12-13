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
int heur=0;
const char*outfile="/work/best.txt";
int *comp, *csize, *queue_;
int ncomp;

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

/* compute components of free set; returns via comp[] and csize[], ncomp */
void compute_comps(void){
  ncomp=0;
  for(int v=0;v<NV;v++) comp[v]=-1;
  for(int v=0;v<NV;v++){
    if(used[v]||cnt[v]!=0||comp[v]>=0) continue;
    int head=0,tail=0; queue_[tail++]=v; comp[v]=ncomp;
    while(head<tail){ int x=queue_[head++];
      for(int i=0;i<6;i++){ int u=nb[x][i]; if(u<0)continue;
        if(used[u]||cnt[u]!=0||comp[u]>=0) continue; comp[u]=ncomp; queue_[tail++]=u; } }
    csize[ncomp]=tail; ncomp++;
  }
}

int extra_bound(int m){
  /* returns upper bound on final length from this node */
  int v=path[m-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(u<0)continue; if(!used[u]&&cnt[u]==1) cand[nc++]=u; }
  if(nc==0) return m;
  if(m+1+freeCount<=best) return m; /* cheap prune signal: bound <= best */
  compute_comps();
  int bestbound=m;
  for(int i=0;i<nc;i++){
    int u=cand[i], mx=0;
    for(int j=0;j<6;j++){ int w=nb[u][j]; if(w<0)continue; if(!used[w]&&cnt[w]==0){ int s=csize[comp[w]]; if(s>mx) mx=s; } }
    int b=m+1+mx;
    if(b>bestbound) bestbound=b;
  }
  return bestbound;
}

long long pruneCnt=0, compCnt=0;
void dfs(int m){
  if((++nodes & 0x1FFF)==0){ if(nowt()>deadline) return; }
  if(m>best){ best=m; memcpy(bestpath,path,sizeof(int)*m); save_best(m);
    fprintf(stderr,"new best %d nodes=%lld t=%.1f\n",best,nodes,nowt()); }
  int v=path[m-1];
  int cand[6],nc=0;
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(u<0)continue; if(!used[u]&&cnt[u]==1) cand[nc++]=u; }
  if(nc==0) return;
  /* strong bound */
  int ub;
  if(m+1+freeCount<=best){ pruneCnt++; return; }
  compCnt++; compute_comps();
  ub=m;
  for(int i=0;i<nc;i++){
    int u=cand[i], mx=0;
    for(int j=0;j<6;j++){ int w=nb[u][j]; if(w<0)continue; if(!used[w]&&cnt[w]==0){ int s=csize[comp[w]]; if(s>mx) mx=s; } }
    int b=m+1+mx; if(b>ub) ub=b;
  }
  if(ub<=best){ pruneCnt++; return; }
  int sc[6];
  for(int i=0;i<nc;i++){ int u=cand[i],s=0; for(int j=0;j<6;j++){int w=nb[u][j]; if(w<0)continue; if(!used[w]&&cnt[w]==0) s++;} sc[i]=s; }
  if(heur==0){ for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1; while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=c;sc[j+1]=s;} }
  else { for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1; while(j>=0&&sc[j]<s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=c;sc[j+1]=s;} }
  for(int i=0;i<nc;i++){
    int u=cand[i]; addv(u); path[m]=u; dfs(m+1); remv(u);
    if(nowt()>deadline) return;
  }
}

int main(int argc,char**argv){
  /* args: d0 d1 d2 tmax heur incumbent */
  D[0]=atoi(argv[1]); D[1]=atoi(argv[2]); D[2]=atoi(argv[3]);
  double tmax=atof(argv[4]); heur=atoi(argv[5]); best=atoi(argv[6]);
  ND=0; for(int i=0;i<3;i++) if(D[i]>1) D[ND++]=D[i];
  NV=D[0]*D[1]*D[2];
  nb=malloc(sizeof(int)*6*NV); used=malloc(sizeof(int)*NV); cnt=malloc(sizeof(int)*NV);
  path=malloc(sizeof(int)*NV); bestpath=malloc(sizeof(int)*NV);
  comp=malloc(sizeof(int)*NV); csize=malloc(sizeof(int)*NV); queue_=malloc(sizeof(int)*NV);
  init_nb();
  deadline=nowt()+tmax;
  int fso[3],nfs=0;
  for(int i=0;i<ND;i++){ int c[3]={0,0,0}; c[i]=1; fso[nfs++]=vidx(c); }
  for(int t=0;t<nfs;t++){
    memset(used,0,sizeof(int)*NV); memset(cnt,0,sizeof(int)*NV); freeCount=NV;
    int start=0; path[0]=start; used[start]=1;
    for(int i=0;i<6;i++){int u=nb[start][i]; if(u<0)continue; if(cnt[u]==0) freeCount--; cnt[u]++;}
    int fs=fso[t]; if(used[fs]||cnt[fs]!=1) continue;
    addv(fs); path[1]=fs; dfs(2); remv(fs);
    fprintf(stderr,"done firststep %d best=%d nodes=%lld prune=%lld comps=%lld t=%.1f\n",t,best,nodes,pruneCnt,compCnt,nowt());
    if(nowt()>deadline) break;
  }
  fprintf(stderr,"FINAL best=%d nodes=%lld\n",best,nodes);
  return 0;
}
