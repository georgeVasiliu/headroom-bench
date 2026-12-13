#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static int inpath[N];
static int cnt[N];
static int P[2*N];
static int lo, hi;

static int s_inpath[N], s_cnt[N], s_P[2*N], s_lo, s_hi;

static int bestP[N];
static int bestlen=0;

static void clear_all(void){
  memset(inpath,0,sizeof(inpath));
  memset(cnt,0,sizeof(cnt));
  lo=hi=N;
}

static inline void add_vertex(int v,int front){
  inpath[v]=1;
  for(int j=0;j<6;j++) cnt[nb[v][j]]++;
  if(front) P[--lo]=v; else P[hi++]=v;
}

static inline void remove_back(void){
  int v=P[hi-1];
  inpath[v]=0;
  for(int j=0;j<6;j++) cnt[nb[v][j]]--;
  hi--;
}
static inline void remove_front(void){
  int v=P[lo];
  inpath[v]=0;
  for(int j=0;j<6;j++) cnt[nb[v][j]]--;
  lo++;
}

/* grow with Warnsdorff-style greedy; mode: 0 = fewest onward, 1 = random candidate, 2 = most onward */
static int mode=0;
static void grow(void){
  int candsF[6],candsB[6],bestc[6];
  while(1){
    int nF=0,nB=0;
    int u=P[lo];
    for(int i=0;i<6;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1) candsF[nF++]=v;}
    u=P[hi-1];
    for(int i=0;i<6;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1) candsB[nB++]=v;}
    if(nF==0&&nB==0) return;
    int *cands; int n; int front;
    if(nF==0){cands=candsB;n=nB;front=0;}
    else if(nB==0){cands=candsF;n=nF;front=1;}
    else if(nF<nB){cands=candsF;n=nF;front=1;}
    else if(nB<nF){cands=candsB;n=nB;front=0;}
    else { if(rnd(2)){cands=candsF;n=nF;front=1;} else {cands=candsB;n=nB;front=0;} }
    int v;
    if(mode==1){ v=cands[rnd(n)]; }
    else {
      int besto = (mode==0)?1000:-1, nb2=0;
      for(int i=0;i<n;i++){
        int w=cands[i]; int o=0;
        for(int j=0;j<6;j++){int t=nb[w][j]; if(!inpath[t]&&cnt[t]==0) o++;}
        if(mode==0){ if(o<besto){besto=o;nb2=0;bestc[nb2++]=w;} else if(o==besto) bestc[nb2++]=w; }
        else { if(o>besto){besto=o;nb2=0;bestc[nb2++]=w;} else if(o==besto) bestc[nb2++]=w; }
      }
      v=bestc[rnd(nb2)];
    }
    add_vertex(v,front);
  }
}

static void save_snapshot(void){
  memcpy(s_inpath,inpath,sizeof(inpath));
  memcpy(s_cnt,cnt,sizeof(cnt));
  s_lo=lo; s_hi=hi;
  memcpy(s_P+lo,P+lo,(hi-lo)*sizeof(int));
}
static void restore_snapshot(void){
  memcpy(inpath,s_inpath,sizeof(inpath));
  memcpy(cnt,s_cnt,sizeof(cnt));
  lo=s_lo; hi=s_hi;
  memcpy(P+lo,s_P+lo,(hi-lo)*sizeof(int));
}

static void save_best(void){
  int len=hi-lo;
  if(len>bestlen){
    bestlen=len;
    memcpy(bestP,P+lo,len*sizeof(int));
  }
}

int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  rngstate ^= (unsigned long long)(argc>2?atoi(argv[2]):12345)*2654435761ULL + 1234567ULL;
  for(int t=0;t<1000;t++) xr();
  /* build neighbor table */
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vidx(x,y,z); int k=0;
    nb[v][k++]=vidx((x+1)%NX,y,z);
    nb[v][k++]=vidx((x+NX-1)%NX,y,z);
    nb[v][k++]=vidx(x,(y+1)%NY,z);
    nb[v][k++]=vidx(x,(y+NY-1)%NY,z);
    nb[v][k++]=vidx(x,y,(z+1)%NZ);
    nb[v][k++]=vidx(x,y,(z+NZ-1)%NZ);
  }
  clock_t t0=clock();
  long long iter=0;
  int curlen=0;
  /* initial */
  clear_all();
  add_vertex(rnd(N),0);
  grow();
  curlen=hi-lo;
  save_best();
  while(1){
    if((iter&1023)==0){
      double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
      if(el>timelimit) break;
    }
    iter++;
    save_snapshot();
    int choice=rnd(100);
    if(choice<45){
      /* truncate back by k */
      int maxk=curlen-1; if(maxk>80)maxk=80;
      int k=1+rnd(maxk);
      for(int i=0;i<k;i++) remove_back();
    } else if(choice<90){
      int maxk=curlen-1; if(maxk>80)maxk=80;
      int k=1+rnd(maxk);
      for(int i=0;i<k;i++) remove_front();
    } else {
      /* keep a random window */
      int L=curlen;
      int wlen = 1 + rnd(L>40?L-40:L-1>0?L-1:1);
      int st = rnd(L-wlen+1);
      int tmp[2*N];
      int nn=wlen;
      memcpy(tmp,P+lo+st,wlen*sizeof(int));
      clear_all();
      for(int i=0;i<nn;i++) add_vertex(tmp[i],0);
    }
    grow();
    int newlen=hi-lo;
    if(newlen>curlen){
      curlen=newlen;
      if(newlen>bestlen) save_best();
    } else if(newlen==curlen){
      if(rnd(100)<40){ curlen=newlen; }
      else restore_snapshot();
    } else {
      restore_snapshot();
    }
    if(iter%2000000==0){
      fprintf(stderr,"iter=%lld best=%d cur=%d t=%.2f\n",iter,bestlen,curlen,((double)(clock()-t0))/CLOCKS_PER_SEC);
    }
  }
  fprintf(stderr,"DONE iter=%lld best=%d t=%.2f\n",iter,bestlen,((double)(clock()-t0))/CLOCKS_PER_SEC);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=bestP[i];
    int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  printf("%d\n",bestlen);
  return 0;
}
