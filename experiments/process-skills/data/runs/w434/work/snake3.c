#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
int nbr[N][6];
int cnt[N];
char inp[N];

int buf[4096]; int s,e;
int logv[4096]; char logat[4096]; char logop[4096]; int logn=0;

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
static inline void addv(int v,int atfront){ addv0(v,atfront); logv[logn]=v; logat[logn]=atfront; logop[logn]=1; logn++; }
static inline void remv(int atfront){ int vv = atfront? buf[s]:buf[e]; remv0(atfront); logv[logn]=vv; logat[logn]=atfront; logop[logn]=0; logn++; }
static void undo(int mark){ while(logn>mark){ logn--; if(logop[logn]) remv0(logat[logn]); else addv0(logv[logn], logat[logn]); } }

static void startpath(int st){
  memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp)); logn=0;
  s=e=2048; buf[s]=st; inp[st]=1;
  for(int k=0;k<6;k++) cnt[nbr[st][k]]++;
}
static void loadpath(int *p,int n){
  startpath(p[0]);
  for(int i=1;i<n;i++) addv0(p[i],0);
}
static inline int opts(int c){
  int o=0;
  for(int k=0;k<6;k++){ int w=nbr[c][k]; if(!inp[w] && cnt[w]==0) o++; }
  return o;
}
int g_mode=0;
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
    if(n<2 || g_mode==2 || rndi(100)<rndprob){ pick = c[rndi(n)]; }
    else {
      int bo = (g_mode==1? -1 : 99), bestc[6], bn=0;
      for(int i=0;i<n;i++){ int o=opts(c[i]); if((g_mode==1? o>bo : o<bo)){bo=o;bn=0;bestc[bn++]=c[i];} else if(o==bo) bestc[bn++]=c[i]; }
      pick = bestc[rndi(bn)];
    }
    addv(pick, front);
  }
}

int best[1024], bestlen=0;
char *outpath;
static void save_best(void){
  FILE *f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<bestlen;i++){ int v=best[i]; int z=v%9, r=v/9, y=r%8, x=r/8; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  outpath = argc>2? argv[2] : "best.txt";
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  int p_plateau = argc>4? atoi(argv[4]) : 100;   /* percent chance accept equal-length */
  int p_worse   = argc>5? atoi(argv[5]) : 5;     /* percent chance accept shorter */
  int Kmax      = argc>6? atoi(argv[6]) : 10;
  int stallLim  = argc>7? atoi(argv[7]) : 3000;  /* iters without improvement before restart from best */
  int glo = argc>8? atoi(argv[8]) : 0;
  int ghi = argc>9? atoi(argv[9]) : 40;
  g_mode = argc>10? atoi(argv[10]) : 0;
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=12345;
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
  startpath(rndi(N)); grow(20);
  int clen=e-s+1;
  bestlen=clen; memcpy(best,buf+s,sizeof(int)*clen); save_best();

  long long stall=0;
  while(now()-t0 < tlim){
    iters++;
    if(logn>2500){
      int tmp[1024]; int n=e-s+1; memcpy(tmp,buf+s,sizeof(int)*n); loadpath(tmp,n);
    }
    int mark=logn;
    int front = rnd()&1;
    int k = 1+rndi(Kmax);
    if(k>clen-2) k=clen-2;
    if(k<1) k=1;
    for(int i=0;i<k;i++) remv(front);
    grow(glo + rndi(ghi-glo+1));
    int nl = e-s+1;
    if(nl>bestlen){ bestlen=nl; memcpy(best,buf+s,sizeof(int)*nl); save_best(); stall=0;
      fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
    else stall++;
    int accept = (nl>clen) || (nl==clen && rndi(100)<p_plateau) || (nl<clen && rndi(100)<p_worse);
    if(accept){ clen=nl; }
    else { undo(mark); }
    if(stall>stallLim){
      stall=0;
      /* restart from best with a big perturbation */
      loadpath(best,bestlen);
      int kk = 1+rndi(bestlen/3+2);
      int fr = rnd()&1;
      for(int i=0;i<kk;i++) remv(fr);
      grow(glo + rndi(ghi-glo+1));
      clen=e-s+1;
      if(clen>bestlen){ bestlen=clen; memcpy(best,buf+s,sizeof(int)*clen); save_best();
        fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
    }
  }
  save_best();
  fprintf(stderr,"best %d iters %lld\n",bestlen,iters);
  printf("%d\n",bestlen);
  return 0;
}
