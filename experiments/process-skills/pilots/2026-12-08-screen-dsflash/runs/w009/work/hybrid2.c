#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbrs[N][6];
static int pathv[N], inpath[N], cnt[N], isfree[N];
static int bestv[N], bestlen=0;
static int freecnt;
static long long nodes=0, nodebudget=0;
static double tstart,tlimit;
static unsigned long long rngstate=88172645463325252ULL;
static int stopflag=0;
static long long pruned_comp=0, restarts=0;
static int mark[N], bfsq[N], stamp=0;

static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int id=bestv[i]; int z=id%NZ; int t=id/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}
static inline void push(int v,int len){
  pathv[len]=v; inpath[v]=len;
  if(isfree[v]){isfree[v]=0;freecnt--;}
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ if(cnt[w]==0){isfree[w]=0;freecnt--;} cnt[w]++; }}
}
static inline void pop(int v){
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ cnt[w]--; if(cnt[w]==0){isfree[w]=1;freecnt++;} }}
  if(cnt[v]==0){isfree[v]=1;freecnt++;}
  inpath[v]=-1;
}

static inline void push2front(int v){
  inpath[v]=0;
  if(isfree[v]){isfree[v]=0;freecnt--;}
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ if(cnt[w]==0){isfree[w]=0;freecnt--;} cnt[w]++; }}
}
static void initgraph(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int id=((x*NY)+y)*NZ+z; int c=0;
    int xs[2]={(x+1)%NX,(x+NX-1)%NX};
    int ys[2]={(y+1)%NY,(y+NY-1)%NY};
    int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<2;i++){ nbrs[id][c++]=((xs[i]*NY)+y)*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+ys[i])*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+y)*NZ+zs[i]; }
  }
}
static void resetstate(void){
  for(int i=0;i<N;i++){inpath[i]=-1;cnt[i]=0;isfree[i]=1;}
  freecnt=N;
}
static inline int allowed(int v,int h){
  if(inpath[v]>=0) return 0;
  if(cnt[v]==0) return 1;
  if(cnt[v]==1){ for(int k=0;k<6;k++) if(nbrs[v][k]==h) return 1; }
  return 0;
}
static int compbound(int h){
  stamp++;
  int qh=0,qt=0; bfsq[qt++]=h; mark[h]=stamp; int sz=1;
  while(qh<qt){
    int v=bfsq[qh++];
    for(int k=0;k<6;k++){
      int w=nbrs[v][k];
      if(mark[w]==stamp) continue;
      if(!allowed(w,h)) continue;
      mark[w]=stamp; bfsq[qt++]=w; sz++;
    }
  }
  return sz;
}
void dfs(int len){
  nodes++;
  if((nodes&255)==0){ if(now()-tstart>tlimit||nodes>=nodebudget) stopflag=1; }
  if(stopflag) return;
  if(len>bestlen){ bestlen=len; memcpy(bestv,pathv,sizeof(int)*len); savebest(); }
  if(len==N){ stopflag=1; return; }
  int h=pathv[len-1];
  int cand[6],nc=0;
  for(int k=0;k<6;k++){ int w=nbrs[h][k]; if(inpath[w]<0 && cnt[w]==1) cand[nc++]=w; }
  if(nc==0) return;
  if(len+1+freecnt<=bestlen) return;
  if(len-1+compbound(h)<=bestlen){ pruned_comp++; return; }
  int key[6];
  for(int i=0;i<nc;i++){
    int w=cand[i],t=0;
    for(int k=0;k<6;k++){ int u=nbrs[w][k]; if(inpath[u]<0 && cnt[u]==0) t++; }
    key[i]=t;
  }
  for(int i=1;i<nc;i++){ int c=cand[i],kk=key[i],j=i-1; while(j>=0&&key[j]>kk){cand[j+1]=cand[j];key[j+1]=key[j];j--;} cand[j+1]=c;key[j+1]=kk; }
  for(int i=0;i<nc-1;i++) if(key[i]==key[i+1] && (rnd()&1)){ int t=cand[i];cand[i]=cand[i+1];cand[i+1]=t; }
  for(int i=0;i<nc;i++){
    push(cand[i],len);
    dfs(len+1);
    pop(cand[i]);
    if(stopflag) return;
  }
}

static void upd_best(int len){ if(len>bestlen){ bestlen=len; memcpy(bestv,pathv,sizeof(int)*len); savebest(); } }
/* try to extend at the tail (pathv[0]) end; returns new len */
static int extend_tail(int len){
  for(;;){
    int t0=pathv[0];
    int cand[6],key[6],nc=0;
    for(int k=0;k<6;k++){int w=nbrs[t0][k]; if(inpath[w]<0&&cnt[w]==1){
        int t=0; for(int q=0;q<6;q++){int u=nbrs[w][q]; if(inpath[u]<0&&cnt[u]==0)t++;}
        cand[nc]=w; key[nc]=t; nc++;}}
    if(nc==0) return len;
    int bi=0; for(int i=1;i<nc;i++) if(key[i]>key[bi]) bi=i;
    if((rnd()%3)==0) bi=(int)(rnd()%(unsigned)nc);
    int w=cand[bi];
    memmove(pathv+1,pathv,sizeof(int)*len);
    for(int i=0;i<=len;i++) inpath[pathv[i]]=i;
    push2front(w);
    len++;
    upd_best(len);
  }
}
static int grow(int len,int mode){
  for(;;){
    int h=pathv[len-1]; int cand[6],key[6],nc=0;
    for(int k=0;k<6;k++){int w=nbrs[h][k]; if(inpath[w]<0&&cnt[w]==1){cand[nc]=w;
        int t=0; for(int q=0;q<6;q++){int u=nbrs[w][q]; if(inpath[u]<0&&cnt[u]==0)t++;}
        key[nc]=t; nc++;}}
    if(nc==0) return len;
    int bi;
    if(mode==0){ bi=0; for(int i=1;i<nc;i++) if(key[i]>key[bi]) bi=i; }
    else if(mode==1){ bi=(int)(rnd()%(unsigned)nc); }
    else { int bk=-1; for(int i=0;i<nc;i++) if(key[i]>bk) bk=key[i];
      int idx[6],m=0; for(int i=0;i<nc;i++) if(key[i]>=bk-1) idx[m++]=i;
      bi=idx[rnd()%(unsigned)m]; }
    push(cand[bi],len); len++;
    if(len>bestlen){ bestlen=len; memcpy(bestv,pathv,sizeof(int)*len); savebest(); }
  }
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):5.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
  int rmax = argc>3?atoi(argv[3]):24;
  initgraph(); resetstate();
  FILE*f=fopen("/work/best.txt","r");
  if(f){ int x,y,z; while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ bestv[bestlen++]=((x*NY)+y)*NZ+z; } fclose(f); }
  tstart=now(); tlimit=tl;
  /* if incumbent invalid length mismatch handled externally */
  if(bestlen==0){
    push((int)(rnd()%N),0); grow(1,2);
    for(int i=bestlen-1;i>=0;i--) pop(pathv[i]);
  }
  while(!stopflag && now()-tstart<tlimit){
    restarts++;
    int r=1+(int)(rnd()%(unsigned)rmax);
    if((rnd()%5)==0) r=(int)(rnd()%(unsigned)(rmax*2+1))+1;
    int plen=bestlen-r;
    int fromscratch=0;
    if(plen<1){ plen=1; fromscratch=1; }
    if(fromscratch){ push((int)(rnd()%N),0); }
    else for(int i=0;i<plen;i++) push(bestv[i],i);
    int mode=(int)(rnd()%3);
    if(mode!=0){
      for(int rep=0;rep<8&&!stopflag;rep++){
        int len=grow(plen, (rnd()%6==0)?1:2);
        for(int i=len-1;i>=plen;i--) pop(pathv[i]);
      }
    } else {
      nodebudget = nodes + 20000 + (long long)(rnd()%80000);
      dfs(plen);
      if(stopflag && now()-tstart>tlimit) { for(int i=plen-1;i>=0;i--) pop(pathv[i]); break; }
      stopflag=0;
    }
    for(int i=plen-1;i>=0;i--) pop(pathv[i]);
    /* safety: state consistency check occasionally */
  }
  fprintf(stderr,"best=%d nodes=%lld comp=%lld restarts=%lld\n",bestlen,nodes,pruned_comp,restarts);
  printf("%d\n",bestlen);
  return 0;
}
