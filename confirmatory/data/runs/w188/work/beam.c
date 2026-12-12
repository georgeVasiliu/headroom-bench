#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define NB ((NV+7)/8)
#define MAXW 3000

int nb[NV][6];

typedef struct { unsigned char cnt[NV]; unsigned char inp[NB]; } St;
static St *beam, *child;
static int *csel, *cpar;      /* child -> vertex, parent index */
static int **sel, **par;      /* history per depth */
static int W;

unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline int getinp(const unsigned char*b,int v){return (b[v>>3]>>(v&7))&1;}
static inline void setinp(unsigned char*b,int v){b[v>>3]|=(unsigned char)(1u<<(v&7));}

int best[NV], bestlen=0;
const char*outf;
static void save(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tlimit=atof(argv[1]);
  W=atoi(argv[2]);
  int noise=atoi(argv[3]);
  if(argc>4) rngstate=(unsigned long long)atoll(argv[4])*2654435761ULL+12345;
  outf=argv[5];
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  if(W>MAXW)W=MAXW;
  beam=malloc(sizeof(St)*(W+2));
  child=malloc(sizeof(St)*(W*6+16));
  csel=malloc(sizeof(int)*(W*6+16)); cpar=malloc(sizeof(int)*(W*6+16));
  int maxd=NV+2;
  sel=malloc(sizeof(int*)*maxd); par=malloc(sizeof(int*)*maxd);
  for(int d=0;d<maxd;d++){sel[d]=malloc(sizeof(int)*W);par[d]=malloc(sizeof(int)*W);}
  int *ord=malloc(sizeof(int)*(W*6+16));
  int *sc=malloc(sizeof(int)*(W*6+16));
  clock_t t0=clock();
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    int nbs=W<NV?W:NV;
    for(int i=0;i<nbs;i++){
      St*s=&beam[i];
      memset(s->cnt,0,NV); memset(s->inp,0,NB);
      int v=(int)(rnd()%(unsigned)NV);
      setinp(s->inp,v);
      for(int t=0;t<6;t++) s->cnt[nb[v][t]]++;
    }
    /* store depth0 as: sel[0][i]=v (vertex), par[0][i]=-1 */
    for(int i=0;i<nbs;i++){
      /* recover start vertex: the one with inp bit set */
      int v=0; for(int k2=0;k2<NV;k2++) if(getinp(beam[i].inp,k2)){v=k2;break;}
      sel[0][i]=v; par[0][i]=-1;
    }
    int ncur=nbs, depth=0, bestdepth=0;
    if(nbs>bestlen){ /* not needed: len 1 */ }
    while(1){
      int nc=0;
      for(int i=0;i<ncur;i++){
        St*p=&beam[i];
        int e=sel[depth][i];
        for(int j=0;j<6;j++){
          int w=nb[e][j];
          if(getinp(p->inp,w)) continue;
          if(p->cnt[w]!=1) continue;
          St*c=&child[nc];
          memcpy(c->cnt,p->cnt,NV); memcpy(c->inp,p->inp,NB);
          setinp(c->inp,w);
          int s=0;
          for(int t=0;t<6;t++){int u=nb[w][t]; if(c->cnt[u]==0) s--; c->cnt[u]++;}
          sc[nc]=s+(noise?(int)(rnd()%(unsigned)noise):0);
          csel[nc]=w; cpar[nc]=i;
          nc++;
        }
      }
      if(nc==0) break;
      int keep = nc<W?nc:W;
      if(nc<=W){
        for(int i=0;i<nc;i++) ord[i]=i;
      } else {
        /* partial selection: simple sort of indices by sc desc */
        for(int i=0;i<nc;i++) ord[i]=i;
        /* qsort indices */
        /* insertion-free: use qsort with comparator on sc */
        /* we implement shell sort to avoid comparator overhead */
        for(int gap=nc/2;gap>0;gap/=2)
          for(int i=gap;i<nc;i++){
            int t=ord[i], ts=sc[t], j=i;
            while(j>=gap && sc[ord[j-gap]]<ts){ord[j]=ord[j-gap];j-=gap;}
            ord[j]=t;
          }
      }
      depth++;
      /* materialize */
      static St tmp;
      for(int i=0;i<keep;i++){
        int ci=ord[i];
        memcpy(&tmp,&child[ci],sizeof(St));
        memcpy(&beam[i],&tmp,sizeof(St));
        sel[depth][i]=csel[ci]; par[depth][i]=cpar[ci];
      }
      ncur=keep; bestdepth=depth;
    }
    int L=bestdepth+1;
    if(L>bestlen){
      bestlen=L;
      int idx=0;
      for(int d=bestdepth;d>=0;d--){
        best[d]=sel[d][idx];
        idx=par[d][idx];
        if(idx<0&&d>0) break;
      }
      save();
    }
    runs++;
  }
  fprintf(stderr,"best=%d runs=%lld time=%.2f W=%d noise=%d\n",bestlen,runs,(double)(clock()-t0)/CLOCKS_PER_SEC,W,noise);
  return 0;
}
