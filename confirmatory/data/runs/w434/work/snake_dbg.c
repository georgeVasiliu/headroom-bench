#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
int nbr[N][6];
int cnt[N];
char inp[N];

int buf[4096]; int s,e;

/* undo log */
int logv[4096]; char logf[4096]; char logop[4096]; int logn=0;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static inline void addv0(int v,int atfront){
  inp[v]=1;
  for(int k=0;k<6;k++) cnt[nbr[v][k]]++;
  if(atfront){ s--; buf[s]=v; } else { e++; buf[e]=v; }
}
static inline void remv0(int atfront){
  int v = atfront? buf[s] : buf[e];
  inp[v]=0;
  for(int k=0;k<6;k++) cnt[nbr[v][k]]--;
  if(atfront) s++; else e--;
}
static inline void addv(int v,int atfront){ addv0(v,atfront); logv[logn]=v; logf[logn]=atfront; logop[logn]=1; logn++; }
static inline void remv(int atfront){ int vv = atfront? buf[s]:buf[e]; remv0(atfront); logv[logn]=vv; logf[logn]=atfront; logop[logn]=0; logn++; }
static void undo(int mark){
  while(logn>mark){
    logn--;
    if(logop[logn]) remv0(logf[logn]);
    else addv0(logv[logn], logf[logn]);
  }
}

static inline int opts(int c){
  int o=0;
  for(int k=0;k<6;k++){ int w=nbr[c][k]; if(!inp[w] && cnt[w]==0) o++; }
  return o;
}

static void grow(int rndprob){
  for(;;){
    int cf[6],nf=0,cb[6],nb=0;
    int f=buf[s], b=buf[e];
    for(int k=0;k<6;k++){ int w=nbr[f][k]; if(!inp[w]&&cnt[w]==1) cf[nf++]=w; }
    for(int k=0;k<6;k++){ int w=nbr[b][k]; if(!inp[w]&&cnt[w]==1) cb[nb++]=w; }
    if(nf==0&&nb==0) return;
    int front;
    if(nf>0&&nb>0) front = (rnd()&1);
    else front = (nf>0);
    int *c = front?cf:cb; int n = front?nf:nb;
    int pick;
    if(n<2 || rndi(100)<rndprob){ pick = c[rndi(n)]; }
    else {
      int bo=99, bestc[6], bn=0;
      for(int i=0;i<n;i++){ int o=opts(c[i]); if(o<bo){bo=o;bn=0;bestc[bn++]=c[i];} else if(o==bo) bestc[bn++]=c[i]; }
      pick = bestc[rndi(bn)];
    }
    addv(pick, front);
    { int pos[N]; for(int i=0;i<N;i++) pos[i]=-1; int n2=e-s+1;
      for(int i=0;i<n2;i++){ int v=buf[s+i]; if(pos[v]>=0){printf("DUP\n");exit(1);} pos[v]=i; }
      for(int i=0;i<n2;i++) for(int k=0;k<6;k++){ int w=nbr[buf[s+i]][k]; int j=pos[w]; if(j>=0&&j!=i-1&&j!=i+1){ printf("CHORD len=%d added %d front=%d at pos %d w=%d j=%d path:",n2,pick,front,i,w,j); for(int q=0;q<n2;q++)printf(" %d",buf[s+q]); printf("\n"); exit(1);} }
    }
  }
}

int checkpath(void){
  int pos[N]; for(int i=0;i<N;i++) pos[i]=-1;
  int n=e-s+1;
  for(int i=0;i<n;i++){ int v=buf[s+i]; if(pos[v]>=0) return 0; pos[v]=i; }
  for(int i=0;i<n;i++) for(int k=0;k<6;k++){ int w=nbr[buf[s+i]][k]; int j=pos[w]; if(j>=0 && j!=i-1 && j!=i+1) return 0; }
  for(int i=0;i<n;i++) if(!inp[buf[s+i]]) return 0;
  return 1;
}
int best[1024], bestlen=0;
char *outpath;

static void save_best(void){
  FILE *f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<bestlen;i++){
    int v=best[i];
    int z=v%9, r=v/9, y=r%8, x=r/8;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  outpath = argc>2? argv[2] : "best.txt";
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  rs = seed*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=12345;
  for(int i=0;i<1000;i++) rnd();

  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z, t=0;
    int xx[6]={(x+1)%7,(x+6)%7,x,x,x,x};
    int yy[6]={y,y,(y+1)%8,(y+7)%8,y,y};
    int zz[6]={z,z,z,z,(z+1)%9,(z+8)%9};
    for(int k=0;k<6;k++) nbr[v][t++]=(xx[k]*8+yy[k])*9+zz[k];
  }

  double t0=now();
  long long iters=0;

  while(now()-t0 < tlim){
    /* fresh random start */
    memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp)); logn=0;
    s=e=2048;
    int st=rndi(N);
    addv(st,0);
    grow(20);
    int clen=e-s+1;
    if(!checkpath()){ fprintf(stderr,"CORRUPT init clen=%d\n",clen);
      FILE*f=fopen("/work/dump.txt","w"); for(int i=0;i<clen;i++){int v=buf[s+i]; fprintf(f,"%d %d %d\n",(v/9)/8,(v/9)%8,v%9);} fclose(f); return 1; }
    if(clen>bestlen){ bestlen=clen; memcpy(best,buf+s,sizeof(int)*clen); save_best();
      fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
    long long stall=0;
    int Kmax=10;
    while(now()-t0 < tlim){
      iters++;
      if(logn>2500){
        int tmp[1024]; int n=e-s+1; memcpy(tmp,buf+s,sizeof(int)*n);
        memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp)); logn=0; s=e=2048;
        for(int i=0;i<n;i++) addv0(tmp[i],0);
      }
      int mark=logn;
      int front = rnd()&1;
      int k = 1+rndi(Kmax);
      if(k>clen-2) k=clen-2;
      if(k<1) k=1;
      for(int i=0;i<k;i++) remv(front);
      grow(5+rndi(35));
      int nl = e-s+1;
      if(!checkpath()){ fprintf(stderr,"CORRUPT at it=%lld nl=%d\n",iters,nl); return 1; }
      if(nl>bestlen){ bestlen=nl; memcpy(best,buf+s,sizeof(int)*nl); save_best(); stall=0;
        fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
      else stall++;
      int accept = (nl>=clen) || (rndi(100)<10);
      if(accept){ clen=nl; }
      else { undo(mark); }
      if(stall>50000) break;
      if(clen<20) break;
    }
  }
  save_best();
  fprintf(stderr,"best %d iters %lld\n",bestlen,iters);
  printf("%d\n",bestlen);
  return 0;
}
