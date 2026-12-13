#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 504
static int nx=7,ny=8,nz=9;
static int nbr[N][6];
static inline int id(int x,int y,int z){return (x*ny+y)*nz+z;}

typedef struct {
  uint64_t occ[8];
  int head, tail, plen;
  int parent;
  int dead;
  int mob;
  short addv;
  signed char endadd;
} State;

static int W = 1024;
static State *lev[700];
static int nlev[700];
static State *gen;
static double tlimit;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static inline int isocc(const State*s,int v){ return (s->occ[v>>6]>>(v&63))&1; }
static inline void setocc(State*s,int v){ s->occ[v>>6]|=1ULL<<(v&63); }

static inline int fclass(const State*s,int u){
  int c=0,last=-1;
  for(int k=0;k<6;k++){ int w=nbr[u][k]; if(isocc(s,w)){ c++; if(c>1) return 2; last=w; } }
  if(c==0) return 0;
  if(last==s->head||last==s->tail) return 1;
  return 2;
}
static inline int deadcontrib(const State*s,int u){
  if(isocc(s,u)) return 0;
  return fclass(s,u)==2;
}
static inline int candok(const State*s,int v,int e){
  if(isocc(s,v)) return 0;
  int c=0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(isocc(s,w)){ if(w!=e) return 0; c=1; } }
  return c;
}

static int seqbuf[1200];
static int save(const State*s){
  int lvl=s->plen-1; int idx=(int)(s-lev[lvl]);
  static int mv[700],en[700];
  int n=0;
  while(lvl>0){ mv[n]=lev[lvl][idx].addv; en[n]=lev[lvl][idx].endadd; n++; idx=lev[lvl][idx].parent; lvl--; }
  int start=lev[0][idx].addv;
  int lo=600,hi=601; seqbuf[600]=start;
  for(int i=n-1;i>=0;i--){ if(en[i]==0) seqbuf[hi++]=mv[i]; else seqbuf[--lo]=mv[i]; }
  FILE*f=fopen("/work/best.txt","w");
  for(int i=lo;i<hi;i++){ int v=seqbuf[i]; int z=v%nz; int y=(v/nz)%ny; int x=v/(nz*ny);
    fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  return hi-lo;
}

static int cmp(const void*a,const void*b){
  const State*x=(const State*)a,*y=(const State*)b;
  if(x->dead!=y->dead) return x->dead-y->dead;
  if(x->mob!=y->mob) return y->mob-x->mob;
  return 0;
}

int main(int argc,char**argv){
  W = argc>1?atoi(argv[1]):1024;
  tlimit = argc>2?atof(argv[2]):20.0;
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
    int v=id(x,y,z); int k=0;
    nbr[v][k++]=id((x+1)%nx,y,z);
    nbr[v][k++]=id((x+nx-1)%nx,y,z);
    nbr[v][k++]=id(x,(y+1)%ny,z);
    nbr[v][k++]=id(x,(y+ny-1)%ny,z);
    nbr[v][k++]=id(x,y,(z+1)%nz);
    nbr[v][k++]=id(x,y,(z+nz-1)%nz);
  }
  int MAXL=690;
  gen=malloc(sizeof(State)*(size_t)(W*13+20));
  lev[0]=malloc(sizeof(State)*N); nlev[0]=N;
  memset(lev[0],0,sizeof(State)*N);
  for(int v=0;v<N;v++){ State*s=&lev[0][v]; setocc(s,v); s->head=s->tail=v; s->plen=1; s->parent=-1; s->dead=0; s->addv=v; s->mob=6; s->endadd=0; }
  for(int l=1;l<MAXL;l++) lev[l]=malloc(sizeof(State)*(size_t)W);
  int bestlvl=0;
  for(int l=1;l<MAXL;l++){
    if(now()>tlimit){ fprintf(stderr,"timeout at level %d\n",l-1); break; }
    int nt=0;
    for(int i=0;i<nlev[l-1];i++){
      State*s=&lev[l-1][i];
      int ends[2]; ends[0]=s->tail; ends[1]=s->head;
      for(int t=0;t<2;t++){
        if(t==1 && s->head==s->tail) continue;
        int e=ends[t];
        for(int k=0;k<6;k++){
          int v=nbr[e][k];
          if(!candok(s,v,e)) continue;
          State*o=&gen[nt];
          *o=*s;
          int aff[16]; int na=0;
          for(int j=0;j<6;j++) aff[na++]=nbr[v][j];
          for(int j=0;j<6;j++) aff[na++]=nbr[e][j];
          int oldd=0;
          for(int j=0;j<na;j++){ int u=aff[j]; if(u==v) continue; oldd+=deadcontrib(s,u); }
          setocc(o,v);
          if(t==0) o->tail=v; else o->head=v;
          int newd=0;
          for(int j=0;j<na;j++){ int u=aff[j]; if(u==v) continue; newd+=deadcontrib(o,u); }
          o->dead = s->dead - oldd + newd;
          o->plen = s->plen+1;
          o->parent = i;
          o->addv = v;
          o->endadd = (signed char)t;
          int mob=0;
          for(int tt=0;tt<2;tt++){
            int ee = tt==0?o->tail:o->head;
            if(tt==1&&o->head==o->tail) continue;
            for(int kk=0;kk<6;kk++){ int u=nbr[ee][kk]; if(candok(o,u,ee)) mob++; }
          }
          o->mob=mob;
          nt++;
        }
      }
    }
    if(nt==0){ fprintf(stderr,"dead at level %d\n",l); break; }
    qsort(gen,nt,sizeof(State),cmp);
    if(nt>W) nt=W;
    memcpy(lev[l],gen,sizeof(State)*(size_t)nt);
    nlev[l]=nt;
    bestlvl=l;
    if(l%10==0) fprintf(stderr,"level %d states %d deadmin %d t=%.1f\n",l+1,nt,lev[l][0].dead,now());
    if(l%10==0) save(&lev[l][0]);
  }
  save(&lev[bestlvl][0]);
  fprintf(stderr,"BESTLEN %d\n",bestlvl+1);
  return 0;
}
