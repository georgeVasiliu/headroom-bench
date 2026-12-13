#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define STRIDE 512

static int adj[N][6];
static int pos[N];
static int K;
static unsigned short *cur, *nxt;
static int *curlen, *nxtlen;
static int *chS; static unsigned short *chV; static unsigned char *chSide; static int *chScore; static int chCount;
static int *bstart; static int *bcnt; static int *order;
static int bestm=0;
static double t0, TL=1000;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

// hash set
#define HS (1<<21)
static unsigned long long *hkey; static int *hgen; static int hcur=1;

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=(((x+1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
}
static inline int okadd(int w,int e){
  for(int i=0;i<6;i++){int u=adj[w][i]; if(pos[u]>=0 && u!=e) return 0;}
  return 1;
}
static void savepath(const unsigned short* p,int m){
  if(m<=bestm) return;
  bestm=m;
  FILE* f=fopen("/work/dev/beam_best.txt.tmp","w");
  for(int i=0;i<m;i++){int v=p[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f); rename("/work/dev/beam_best.txt.tmp","/work/dev/beam_best.txt");
  fprintf(stderr,"%.2f len=%d\n",now()-t0,m);
}
static inline unsigned long long hashp(const unsigned short*p,int m){
  unsigned long long h=1469598103934665603ULL;
  for(int i=0;i<m;i++){ h^=p[i]; h*=1099511628211ULL; }
  return h;
}
static int dedup(const unsigned short*p,int m){
  unsigned long long h=hashp(p,m);
  unsigned idx=(unsigned)(h & (HS-1));
  for(int k=0;k<8;k++){
    unsigned j=(idx+k)&(HS-1);
    if(hgen[j]!=hcur){ hgen[j]=hcur; hkey[j]=h; return 1; }
    if(hkey[j]==h) return 0;
  }
  return 1;
}
int main(int argc,char**argv){
  TL = argc>1?atof(argv[1]):30.0;
  K = argc>2?atoi(argv[2]):20000;
  int heur = argc>3?atoi(argv[3]):0;
  if(argc>4) rs = strtoull(argv[4],0,10)*2654435761ULL+7;
  build();
  cur=malloc((size_t)K*STRIDE*2); nxt=malloc((size_t)K*STRIDE*2);
  curlen=malloc(K*4); nxtlen=malloc(K*4);
  chS=malloc((size_t)K*12*4); chV=malloc((size_t)K*12*2); chSide=malloc((size_t)K*12); chScore=malloc((size_t)K*12*4);
  bstart=malloc(64*4); bcnt=malloc(64*4); order=malloc((size_t)K*12*4);
  hkey=malloc((size_t)HS*8); hgen=calloc(HS,4);
  for(int i=0;i<N;i++) pos[i]=-1;
  int nstates=N;
  if(nstates>K) nstates=K;
  for(int i=0;i<nstates;i++){ cur[(size_t)i*STRIDE]=i; curlen[i]=1; }
  t0=now();
  int NB=32;
  while(nstates>0){
    if(curlen[0]>bestm) savepath(cur,curlen[0]);
    if(now()-t0>TL) break;
    chCount=0; int deadmax=0;
    for(int s=0;s<nstates;s++){
      unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
      for(int i=0;i<len;i++) pos[base[i]]=i;
      int e0=base[0], e1=base[len-1];
      for(int side=0;side<2;side++){
        int e = side?e1:e0;
        for(int j=0;j<6;j++){
          int w=adj[e][j];
          if(pos[w]>=0) continue;
          if(!okadd(w,e)) continue;
          pos[w]=len;
          int sc=0;
          for(int q=0;q<6;q++){int u=adj[w][q]; if(pos[u]<0 && okadd(u,w)) sc++;}
          for(int q=0;q<6;q++){int u=adj[e][q]; if(pos[u]<0 && okadd(u,e)) sc++;}
          pos[w]=-1;
          if(sc==0){ if(len+1>deadmax) deadmax=len+1; continue; }
          chS[chCount]=s; chV[chCount]=w; chSide[chCount]=side; chScore[chCount]=sc; chCount++;
        }
      }
      for(int i=0;i<len;i++) pos[base[i]]=-1;
    }
    if(deadmax>bestm){
      // materialize one dead path for output: find a dead child
      // regenerate quickly
      int found=0;
      for(int s=0;s<nstates && !found;s++){
        unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
        for(int i=0;i<len;i++) pos[base[i]]=i;
        int e0=base[0], e1=base[len-1];
        for(int side=0;side<2&&!found;side++){ int e=side?e1:e0;
          for(int j=0;j<6&&!found;j++){ int w=adj[e][j]; if(pos[w]>=0)continue; if(!okadd(w,e))continue;
            pos[w]=len; int sc=0;
            for(int q=0;q<6;q++){int u=adj[w][q]; if(pos[u]<0&&okadd(u,w))sc++;}
            for(int q=0;q<6;q++){int u=adj[e][q]; if(pos[u]<0&&okadd(u,e))sc++;}
            pos[w]=-1;
            if(sc==0){ unsigned short tmp[STRIDE];
              if(side==0){tmp[0]=w; for(int i=0;i<len;i++)tmp[i+1]=base[i];} else {for(int i=0;i<len;i++)tmp[i]=base[i]; tmp[len]=w;}
              savepath(tmp,len+1); found=1; }
          }
        }
        for(int i=0;i<len;i++) pos[base[i]]=-1;
      }
    }
    if(chCount==0){ fprintf(stderr,"beam exhausted at len %d\n",curlen[0]); break; }
    for(int i=0;i<NB;i++) bcnt[i]=0;
    for(int i=0;i<chCount;i++){ int s=chScore[i]; int b = heur==0? s : (12-s); if(b<0)b=0; if(b>=NB)b=NB-1; bcnt[b]++; }
    int acc=0; for(int i=0;i<NB;i++){ bstart[i]=acc; acc+=bcnt[i]; }
    { int *fill=malloc(NB*4); for(int i=0;i<NB;i++) fill[i]=bstart[i];
      for(int i=0;i<chCount;i++){ int s=chScore[i]; int b=heur==0? s : (12-s); if(b<0)b=0; if(b>=NB)b=NB-1; order[fill[b]++]=i; }
      free(fill); }
    // shuffle within buckets
    { int p=0; while(p<chCount){ int b=order[p]; int e=bstart[b]+bcnt[b]; // bucket b may be non-contiguous? it is contiguous
        // find run
        int q=p; while(q<chCount && order[q]==order[p] && 0) q++;
        p++; }
      // simpler: shuffle whole order array preserving bucket structure via per-bucket shuffle
      for(int b=0;b<NB;b++){ int st=bstart[b], en=st+bcnt[b];
        for(int i=en-1;i>st;i--){ int j=st+(int)(xr()%(unsigned long long)(i-st+1)); int t=order[i];order[i]=order[j];order[j]=t; } }
    }
    hcur++;
    int take=0;
    for(int t=0;t<chCount && take<K;t++){
      int ci=order[t]; int s=chS[ci]; int w=chV[ci]; int side=chSide[ci];
      unsigned short* base=cur+(size_t)s*STRIDE; int len=curlen[s];
      unsigned short* dst=nxt+(size_t)take*STRIDE;
      if(side==0){ dst[0]=w; memcpy(dst+1,base,(size_t)len*2); }
      else { memcpy(dst,base,(size_t)len*2); dst[len]=w; }
      int m=len+1;
      if(dst[0]>dst[m-1]){ for(int i=0,j=m-1;i<j;i++,j--){unsigned short tmp=dst[i];dst[i]=dst[j];dst[j]=tmp;} }
      if(!dedup(dst,m)) continue;
      nxtlen[take]=m; take++;
    }
    unsigned short* sw=cur; cur=nxt; nxt=sw;
    int* si=curlen; curlen=nxtlen; nxtlen=si;
    nstates=take;
  }
  if(nstates>0 && curlen[0]>bestm) savepath(cur,curlen[0]);
  fprintf(stderr,"final best=%d time=%.1f\n",bestm,now()-t0);
  return 0;
}
