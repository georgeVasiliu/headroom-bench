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
static int loadfile(const char*path,int*out){
  FILE *f=fopen(path,"r"); if(!f) return 0;
  int n=0,x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ out[n++]=(x*8+y)*9+z; if(n>=1000) break; }
  fclose(f); return n;
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  outpath = argc>2? argv[2] : "best.txt";
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  int p_worse  = argc>4? atoi(argv[4]) : 8;
  int Kmax     = argc>5? atoi(argv[5]) : 20;
  int stallLim = argc>6? atoi(argv[6]) : 8000;
  int glo      = argc>7? atoi(argv[7]) : 0;
  int ghi      = argc>8? atoi(argv[8]) : 40;
  g_mode       = argc>9? atoi(argv[9]) : 0;
  int R        = argc>10? atoi(argv[10]) : 1;   /* regrowth attempts per move */
  const char *initf = argc>11? argv[11] : "";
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
  if(initf[0]){
    int n=loadfile(initf,best);
    if(n>0){ bestlen=n; memcpy(best,best,0); }
  }
  if(bestlen==0){
    startpath(rndi(N)); grow(20);
    bestlen=e-s+1; memcpy(best,buf+s,sizeof(int)*bestlen);
  }
  save_best();
  int curp[1024]; memcpy(curp,best,sizeof(int)*bestlen);
  int clen=bestlen;
  loadpath(curp,clen);

  long long stall=0;
  int kcur=Kmax;
  while(now()-t0 < tlim){
    iters++;
    if(logn>2500){ int tmp[1024]; int n=e-s+1; memcpy(tmp,buf+s,sizeof(int)*n); loadpath(tmp,n); }
    int mark=logn;
    int twoEnds = (rndi(100)<25);
    int k = 1+rndi(kcur);
    if(k>clen-2) k=clen-2; if(k<1) k=1;
    int k2=0;
    if(twoEnds){ k2=1+rndi(kcur); if(k+k2>clen-3) k2=clen-3-k; if(k2<0)k2=0; }
    int f1 = rnd()&1;
    for(int i=0;i<k;i++) remv(f1);
    for(int i=0;i<k2;i++) remv(!f1);
    int bestnl=-1, bestmark=-1; int bestp[1024];
    for(int r=0;r<R;r++){
      int m2=logn;
      grow(glo + rndi(ghi-glo+1));
      int nl2=e-s+1;
      if(nl2>bestnl){ bestnl=nl2; bestmark=m2; memcpy(bestp,buf+s,sizeof(int)*nl2); }
      if(r<R-1) undo(m2);
    }
    int nl=bestnl; int reloaded=0;
    if(bestmark!=mark){ loadpath(bestp,bestnl); reloaded=1; }
    if(nl>bestlen){ bestlen=nl; memcpy(best,buf+s,sizeof(int)*nl); save_best(); stall=0;
      fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
    else stall++;
    int accept = (nl>=clen) || (rndi(100)<p_worse);
    if(accept){ clen=nl; memcpy(curp,buf+s,sizeof(int)*nl); }
    else { if(reloaded) loadpath(curp,clen); else undo(mark); }
    if(stall>stallLim){
      stall=0;
      loadpath(best,bestlen);
      int kk = 1+rndi(bestlen/2+2);
      int fr = rnd()&1;
      for(int i=0;i<kk;i++) remv(fr);
      grow(glo + rndi(ghi-glo+1));
      clen=e-s+1; memcpy(curp,buf+s,sizeof(int)*clen);
      if(clen>bestlen){ bestlen=clen; memcpy(best,buf+s,sizeof(int)*clen); save_best();
        fprintf(stderr,"improve %d it=%lld (%.1fs)\n",bestlen,iters,now()-t0); }
    }
  }
  save_best();
  fprintf(stderr,"best %d iters %lld\n",bestlen,iters);
  printf("%d\n",bestlen);
  return 0;
}
