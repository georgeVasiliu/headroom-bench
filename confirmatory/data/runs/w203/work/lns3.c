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
  int key;
  short addv;
  signed char endadd;
} State;

static int W = 256;
static State *lev[700];
static int nlev[700];
static State *gen;
static double tlimit;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int JIT=4, KB=0, DEDUP=1;
static int stamp[504*504];
static int stampval=0;
static int gbest=0;
static int base[1300], baselen=0;
static int KMAX=30, RMAX=6;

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

static int seqbuf[1500];
static int save(const State*s){
  int lvl=s->plen-baselen; int idx=(int)(s-lev[lvl]);
  static int mv[700],en[700];
  int n=0;
  while(lvl>0){ mv[n]=lev[lvl][idx].addv; en[n]=lev[lvl][idx].endadd; n++; idx=lev[lvl][idx].parent; lvl--; }
  int lo=750,hi=750;
  for(int i=0;i<baselen;i++) seqbuf[hi++]=base[i];
  for(int i=n-1;i>=0;i--){ if(en[i]==0) seqbuf[hi++]=mv[i]; else seqbuf[--lo]=mv[i]; }
  FILE*f=fopen("/work/best.txt","w");
  for(int i=lo;i<hi;i++){ int v=seqbuf[i]; int z=v%nz; int y=(v/nz)%ny; int x=v/(nz*ny);
    fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
  return hi-lo;
}

static int cmp(const void*a,const void*b){
  const State*x=(const State*)a,*y=(const State*)b;
  if(x->key!=y->key) return x->key-y->key;
  if(x->mob!=y->mob) return y->mob-x->mob;
  return 0;
}

static int load(void){
  FILE*f=fopen("/work/best.txt","r");
  if(!f) return 0;
  int n=0,x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3) base[n++]=id(x,y,z);
  fclose(f);
  baselen=n;
  return n;
}

static void build_state(State*s){
  memset(s,0,sizeof(State));
  for(int i=0;i<baselen;i++) setocc(s,base[i]);
  s->head=base[0]; s->tail=base[baselen-1]; s->plen=baselen; s->parent=-1;
  int dd=0;
  for(int v=0;v<N;v++) if(!isocc(s,v)) dd+=deadcontrib(s,v);
  s->dead=dd; s->mob=0; s->key=0; s->addv=0; s->endadd=0;
}

int main(int argc,char**argv){
  W = argc>1?atoi(argv[1]):256;
  tlimit = argc>2?atof(argv[2]):20.0;
  JIT = argc>3?atoi(argv[3]):4;
  KB  = argc>4?atoi(argv[4]):0;
  DEDUP = argc>5?atoi(argv[5]):1;
  KMAX = argc>6?atoi(argv[6]):30;
  RMAX = argc>7?atoi(argv[7]):6;
  if(argc>8) rs=strtoull(argv[8],0,10);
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
  gen=malloc(sizeof(State)*(size_t)((W>N?W:N)*13+20));
  lev[0]=malloc(sizeof(State)*4);
  for(int l=1;l<MAXL;l++) lev[l]=malloc(sizeof(State)*(size_t)W);
  memset(stamp,0,sizeof(stamp));
  load();
  gbest=baselen;
  fprintf(stderr,"loaded %d\n",gbest);
  long long runs=0, impr=0;
  while(now()<tlimit){
    runs++;
    load();
    int m=baselen;
    if(m<2) break;
    int k=1+rndi(KMAX);
    if(k>=m) k=m-1;
    int L0=m-k;
    int side=rndi(2);
    if(side==1){ static int tmp[1300]; for(int i=0;i<L0;i++) tmp[i]=base[m-L0+i]; for(int i=0;i<L0;i++) base[i]=tmp[i]; }
    baselen=L0;
    /* forced random extensions */
    int r=rndi(RMAX+1);
    for(int it=0;it<r;it++){
      State tmp; build_state(&tmp);
      int cand[16]; int nc=0;
      int e[2]; e[0]=tmp.tail; e[1]=tmp.head;
      for(int t=0;t<2;t++){
        if(t==1&&tmp.head==tmp.tail) continue;
        for(int kk=0;kk<6;kk++){ int v=nbr[e[t]][kk]; if(candok(&tmp,v,e[t])) cand[nc++]=v; }
      }
      if(nc==0) break;
      int v=cand[rndi(nc)];
      int at=0;
      for(int kk=0;kk<6;kk++) if(nbr[v][kk]==tmp.head) at=1;
      if(at){ memmove(base+1,base,sizeof(int)*baselen); base[0]=v; baselen++; }
      else base[baselen++]=v;
    }
    State*s0=&lev[0][0];
    build_state(s0);
    nlev[0]=1;
    int bestlvl=0;
    for(int l=1;l<MAXL;l++){
      int nt=0;
      for(int i=0;i<nlev[l-1];i++){
        State*s=&lev[l-1][i];
        int ends[2]; ends[0]=s->tail; ends[1]=s->head;
        for(int t=0;t<2;t++){
          if(t==1 && s->head==s->tail) continue;
          int e=ends[t];
          for(int kk=0;kk<6;kk++){
            int v=nbr[e][kk];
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
              for(int k3=0;k3<6;k3++){ int u=nbr[ee][k3]; if(candok(o,u,ee)) mob++; }
            }
            o->mob=mob;
            o->key = o->dead - KB*mob + (JIT>1?rndi(JIT):0);
            nt++;
          }
        }
      }
      if(nt==0) break;
      qsort(gen,nt,sizeof(State),cmp);
      if(DEDUP){
        int nk=0; stampval++;
        for(int i=0;i<nt && nk<W;i++){
          int a=gen[i].head,b=gen[i].tail;
          if(a>b){int t2=a;a=b;b=t2;}
          int idx=a*N+b;
          if(stamp[idx]==stampval) continue;
          stamp[idx]=stampval;
          if(nk!=i) gen[nk]=gen[i];
          nk++;
        }
        nt=nk;
      } else { if(nt>W) nt=W; }
      memcpy(lev[l],gen,sizeof(State)*(size_t)nt);
      nlev[l]=nt;
      bestlvl=l;
    }
    if(runs<=6) fprintf(stderr,"run %lld L0=%d r=%d bestlvl=%d tot=%d\n",runs,L0,r,bestlvl,baselen+bestlvl);
    int tot=baselen+bestlvl;
    if(tot>gbest){ gbest=tot; impr++; save(&lev[bestlvl][0]);
      fprintf(stderr,"run %lld improve %d t=%.1f\n",runs,gbest,now()); }
  }
  fprintf(stderr,"GBEST %d runs %lld impr %lld\n",gbest,runs,impr);
  return 0;
}
