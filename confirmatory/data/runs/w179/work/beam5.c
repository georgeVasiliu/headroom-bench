#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define MAXL 340
#define AW (2*MAXL+16)
#define OFF (MAXL+8)

int nb[N][6];
unsigned char adjmat[N][(N+7)/8];
unsigned int rv1[N], rv2[N];
unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

typedef struct {
  unsigned short A[AW];
  short pos[N];
  unsigned char cnt[N];
  short lo, hi;
  short p;
  unsigned int h1, h2;
} St;

static int stamp[N]; static int stampver=1;
static inline int epv(const St*s, int x){ return (x==s->A[s->lo] || x==s->A[s->hi]); }

static inline int pot_old(const St*s,int w){
  if(s->pos[w]>=0) return 0;
  int c=s->cnt[w];
  if(c==0) return 1;
  if(c==1){ for(int k=0;k<6;k++){int x=nb[w][k]; if(s->pos[x]>=0) return epv(s,x);} }
  return 0;
}
static inline int pot_new(const St*s,int w,int u,int h){
  if(w==u) return 0;
  if(s->pos[w]>=0) return 0;
  int c=s->cnt[w] + (int)((adjmat[u][w>>3]>>(w&7))&1);
  if(c==0) return 1;
  if(c==1){
    for(int k=0;k<6;k++){ int x=nb[w][k];
      if(x==u) return 1;
      if(s->pos[x]>=0) return (x==h)?((s->lo==s->hi)?1:0):epv(s,x);
    }
  }
  return 0;
}

/* candidate scoring */
static inline int score_cand(const St*s,int side,int u,int*pp,unsigned*h1,unsigned*h2){
  int h = side? s->A[s->lo] : s->A[s->hi];
  int aff[16]; int na=0;
  stampver++;
  stamp[u]=stampver; aff[na++]=u;
  for(int k=0;k<6;k++){int w=nb[u][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;}}
  for(int k=0;k<6;k++){int w=nb[h][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;}}
  int oldp=0,newp=0;
  for(int i=0;i<na;i++){ oldp+=pot_old(s,aff[i]); }
  for(int i=0;i<na;i++){ newp+=pot_new(s,aff[i],u,h); }
  *pp = s->p + newp - oldp;
  *h1 = s->h1 + rv1[u]; *h2 = s->h2 + rv2[u];
  return *pp;
}

static unsigned char ispot[N]; static unsigned char vis[N]; static short queue_[N];
static int reach_bound(const St*s){
  for(int w=0;w<N;w++){
    ispot[w]=0;
    if(s->pos[w]>=0) continue;
    int c=s->cnt[w];
    if(c==0) ispot[w]=1;
    else if(c==1){ for(int k=0;k<6;k++){int x=nb[w][k]; if(s->pos[x]>=0){ ispot[w]=(unsigned char)epv(s,x); break; } } }
  }
  memset(vis,0,sizeof vis);
  int qh=0,qt=0,cnt=0;
  int h1=s->A[s->lo], h2=s->A[s->hi];
  vis[h1]=1; queue_[qt++]=(short)h1;
  if(h2!=h1){vis[h2]=1;queue_[qt++]=(short)h2;}
  int nroot=qt;
  while(qh<qt){
    int v=queue_[qh++];
    for(int k=0;k<6;k++){ int x=nb[v][k];
      if(!vis[x] && ispot[x]){ vis[x]=1; queue_[qt++]=(short)x; cnt++; }
    }
  }
  int leaves=0;
  for(int i=nroot;i<qt;i++){ int w=queue_[i]; int dg=0;
    for(int k=0;k<6;k++) if(vis[nb[w][k]]) dg++;
    if(dg<=1) leaves++; }
  if(leaves>2) cnt-=leaves-2;
  return cnt;
}
static void apply(const St*s,St*t,int side,int u,int pn){
  memcpy(t,s,sizeof(St));
  int h = side? s->A[s->lo] : s->A[s->hi];
  if(side){ t->lo--; t->A[t->lo]=(unsigned short)u; t->pos[u]=t->lo; }
  else    { t->hi++; t->A[t->hi]=(unsigned short)u; t->pos[u]=t->hi; }
  for(int k=0;k<6;k++) t->cnt[nb[u][k]]++;
  t->p=(short)pn; t->h1=s->h1+rv1[u]; t->h2=s->h2+rv2[u];
}

typedef struct { int sc, pn, par, side, u; unsigned h1,h2; } Ent;

static int bestlen=0; unsigned short bestpath[MAXL];
static void save_best(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){ int v=(int)bestpath[i]; fprintf(f,"%d %d %d\n", v%7,(v/7)%8, v/56); }
  fclose(f);
}
static int cmpEnt(const void*a,const void*b){
  const Ent*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return x->par-y->par;
}
/* min-heap on sc */
static Ent *hp; static int hn, hcap;
static inline void hpush(Ent e){
  if(hn<hcap){ int i=hn++; hp[i]=e;
    while(i>0){ int p=(i-1)>>1; if(hp[p].sc<=hp[i].sc) break; Ent t=hp[p]; hp[p]=hp[i]; hp[i]=t; i=p; }
  } else if(e.sc>hp[0].sc){ hp[0]=e; int i=0;
    for(;;){ int l=2*i+1,r=l+1,m=i;
      if(l<hn && hp[l].sc<hp[m].sc) m=l;
      if(r<hn && hp[r].sc<hp[m].sc) m=r;
      if(m==i) break; Ent t=hp[m]; hp[m]=hp[i]; hp[i]=t; i=m; }
  }
}

int main(int argc,char**argv){
  int B = argc>1? atoi(argv[1]) : 3000;
  double tlimit = argc>2? atof(argv[2]) : 20.0;
  int mode = argc>3? atoi(argv[3]) : 0;
  if(argc>4) rs ^= (unsigned long long)atoll(argv[4])*0x9E3779B97F4A7C15ULL+7;
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=x+7*(y+8*z);
    nb[v][0]=((x+1)%7)+7*(y+8*z); nb[v][1]=((x+6)%7)+7*(y+8*z);
    nb[v][2]=x+7*(((y+1)%8)+8*z); nb[v][3]=x+7*(((y+7)%8)+8*z);
    nb[v][4]=x+7*(y+8*((z+1)%9)); nb[v][5]=x+7*(y+8*((z+8)%9));
  }
  memset(adjmat,0,sizeof adjmat); for(int v=0;v<N;v++) for(int k=0;k<6;k++) adjmat[v][nb[v][k]>>3]|=1<<(nb[v][k]&7);
  for(int i=0;i<N;i++){ rv1[i]=(unsigned int)(rnd()>>16); rv2[i]=(unsigned int)(rnd()>>16); }
  int B0 = B<N?N:B;
  St *beam=malloc(sizeof(St)*(size_t)B0), *nbeam=malloc(sizeof(St)*(size_t)B0), *scr=malloc(sizeof(St));
  hp=malloc(sizeof(Ent)*(size_t)B0); hcap=B;
  clock_t start=clock();
  int nb_=0;
  for(int v=0;v<N;v++){
    St*s=&beam[nb_++]; memset(s,0,sizeof(St));
    for(int i=0;i<N;i++) s->pos[i]=-1;
    s->lo=OFF; s->hi=OFF-1; s->hi++; s->A[s->hi]=(unsigned short)v; s->pos[v]=s->hi;
    for(int k=0;k<6;k++) s->cnt[nb[v][k]]++;
    s->p=N-1; s->h1=rv1[v]; s->h2=rv2[v];
  }
  int L=1;
  while(nb_>0){
    double el=(double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    if(L>bestlen){ bestlen=L; memcpy(bestpath,beam[0].A+beam[0].lo,L*sizeof(unsigned short)); save_best(); }
    hn=0;
    for(int i=0;i<nb_;i++){
      St*s=&beam[i];
      for(int side=0;side<2;side++){
        int h= side? s->A[s->lo] : s->A[s->hi];
        for(int k=0;k<6;k++){
          int u=nb[h][k];
          if(s->pos[u]>=0) continue;
          if(s->cnt[u]!=1) continue;
          int pn; unsigned h1,h2;
          int p2=score_cand(s,side,u,&pn,&h1,&h2);
          Ent e; e.pn=pn; e.par=i; e.side=side; e.u=u; e.h1=h1; e.h2=h2;
          if(mode==3){ apply(s,scr,side,u,pn); e.sc = reach_bound(scr)*16 + (int)(rnd()&15); }
          else if(mode==5||mode==6){ apply(s,scr,side,u,pn); int U=reach_bound(scr); int br=0;
            for(int sd2=0;sd2<2;sd2++){ int h2= sd2? scr->A[scr->lo]:scr->A[scr->hi];
              for(int k=0;k<6;k++){int w2=nb[h2][k]; if(scr->pos[w2]<0&&scr->cnt[w2]==1) br++;} }
            if(mode==5) e.sc=U*16+(int)(rnd()&15); else e.sc=U*256+br*16+(int)(rnd()&15); }
          else e.sc = p2*16 + (int)(rnd()&15);
          if(mode==1) e.sc=(int)(rnd()&0x7fffffff); if(mode==2) e.sc=p2*16+(int)(rnd()&4095);
          hpush(e);
        }
      }
    }
    if(hn==0) break;
    qsort(hp,hn,sizeof(Ent),cmpEnt);
    int nb2=0;
    for(int i=0;i<hn && nb2<B;i++){
      Ent*e=&hp[i];
      apply(&beam[e->par],&nbeam[nb2],e->side,e->u,e->pn);
      nb2++;
    }
    memcpy(beam,nbeam,sizeof(St)*(size_t)nb2);
    nb_=nb2; L++;
    if((L&20)==0){int chk=0; for(int w=0;w<N;w++) chk+=pot_old(&beam[0],w);
      fprintf(stderr,"L=%d beam=%d p=%d chk=%d t=%.2f\n",L,nb_,(int)beam[0].p,chk,(double)(clock()-start)/CLOCKS_PER_SEC);}
  }
  printf("BEST %d\n",bestlen);
  return 0;
}
