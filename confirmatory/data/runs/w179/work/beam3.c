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
static inline int epv(const St*s,int x){ return (x==s->A[s->lo]||x==s->A[s->hi]); }
static inline int pot_old(const St*s,int w){
  if(s->pos[w]>=0) return 0; int c=s->cnt[w]; if(c==0) return 1;
  if(c==1){for(int k=0;k<6;k++){int x=nb[w][k]; if(s->pos[x]>=0) return epv(s,x);}} return 0; }
static inline int pot_new(const St*s,int w,int u,int h){
  if(w==u) return 0; if(s->pos[w]>=0) return 0;
  int c=s->cnt[w]+(int)((adjmat[u][w>>3]>>(w&7))&1);
  if(c==0) return 1;
  if(c==1){for(int k=0;k<6;k++){int x=nb[w][k]; if(x==u) return 1; if(s->pos[x]>=0) return (x==h)?((s->lo==s->hi)?1:0):epv(s,x);}}
  return 0; }
static inline int score_cand(const St*s,int side,int u,int*pp){
  int h = side? s->A[s->lo] : s->A[s->hi];
  int aff[16]; int na=0; stampver++;
  stamp[u]=stampver; aff[na++]=u;
  for(int k=0;k<6;k++){int w=nb[u][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;}}
  for(int k=0;k<6;k++){int w=nb[h][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;}}
  int oldp=0,newp=0;
  for(int i=0;i<na;i++) oldp+=pot_old(s,aff[i]);
  for(int i=0;i<na;i++) newp+=pot_new(s,aff[i],u,h);
  *pp = s->p + newp - oldp; return *pp;
}
static void apply(const St*s,St*t,int side,int u,int pn){
  memcpy(t,s,sizeof(St));
  int h = side? s->A[s->lo] : s->A[s->hi];
  if(side){ t->lo--; t->A[t->lo]=(unsigned short)u; t->pos[u]=t->lo; }
  else    { t->hi++; t->A[t->hi]=(unsigned short)u; t->pos[u]=t->hi; }
  for(int k=0;k<6;k++) t->cnt[nb[u][k]]++;
  t->p=(short)pn; t->h1=s->h1+rv1[u]; t->h2=s->h2+rv2[u];
}
/* greedy dive from state d (mutated). returns final length */
static int dive(St*d,int policy){
  for(;;){
    int cU[12],cS[12],nc=0;
    for(int side=0;side<2;side++){
      int h= side? d->A[d->lo] : d->A[d->hi];
      for(int k=0;k<6;k++){int u=nb[h][k]; if(d->pos[u]>=0) continue; if(d->cnt[u]!=1) continue; cU[nc]=u; cS[nc]=side; nc++;}
    }
    if(nc==0) break;
    int i;
    if(policy==0) i=(int)(rnd()%(unsigned)nc);
    else {
      int bo=9999,bc=-1;
      for(int j=0;j<nc;j++){ int w=cU[j]; int on=0;
        for(int k=0;k<6;k++){int z=nb[w][k]; if(d->pos[z]<0 && d->cnt[z]==0) on++;}
        if(on<bo){bo=on;bc=0;} else if(on==bo) bc=1; }
      int cand[12]; int nk=0;
      for(int j=0;j<nc;j++){ int w=cU[j]; int on=0;
        for(int k=0;k<6;k++){int z=nb[w][k]; if(d->pos[z]<0 && d->cnt[z]==0) on++;}
        if(on==bo) cand[nk++]=j; }
      i=cand[(int)(rnd()%(unsigned)nk)];
    }
    int u=cU[i], side=cS[i], pn;
    score_cand(d,side,u,&pn);
    if(side){ d->lo--; d->A[d->lo]=(unsigned short)u; d->pos[u]=d->lo; }
    else    { d->hi++; d->A[d->hi]=(unsigned short)u; d->pos[u]=d->hi; }
    for(int k=0;k<6;k++) d->cnt[nb[u][k]]++;
    d->p=(short)pn;
  }
  return d->hi-d->lo+1;
}

typedef struct { int sc, pn, par, side, u; unsigned h1,h2; } Ent;
static int bestlen=0; unsigned short bestpath[MAXL];
static void save_best(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){int v=(int)bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
static int cmpEnt(const void*a,const void*b){const Ent*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return x->par-y->par;}
static Ent *hp; static int hn,hcap;
static inline void hpush(Ent e){
  if(hn<hcap){int i=hn++; hp[i]=e;
    while(i>0){int p=(i-1)>>1; if(hp[p].sc<=hp[i].sc) break; Ent t=hp[p];hp[p]=hp[i];hp[i]=t;i=p;}}
  else if(e.sc>hp[0].sc){hp[0]=e; int i=0;
    for(;;){int l=2*i+1,r=l+1,m=i;
      if(l<hn&&hp[l].sc<hp[m].sc)m=l; if(r<hn&&hp[r].sc<hp[m].sc)m=r;
      if(m==i)break; Ent t=hp[m];hp[m]=hp[i];hp[i]=t;i=m;}}
}

int main(int argc,char**argv){
  int B = argc>1? atoi(argv[1]):300;
  double tlimit = argc>2? atof(argv[2]):20.0;
  int policy = argc>3? atoi(argv[3]):0;
  int R = argc>4? atoi(argv[4]):1;
  if(argc>5) rs ^= (unsigned long long)atoll(argv[5])*0x9E3779B97F4A7C15ULL+7;
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){int v=x+7*(y+8*z);
    nb[v][0]=((x+1)%7)+7*(y+8*z); nb[v][1]=((x+6)%7)+7*(y+8*z);
    nb[v][2]=x+7*(((y+1)%8)+8*z); nb[v][3]=x+7*(((y+7)%8)+8*z);
    nb[v][4]=x+7*(y+8*((z+1)%9)); nb[v][5]=x+7*(y+8*((z+8)%9));}
  memset(adjmat,0,sizeof adjmat);
  for(int v=0;v<N;v++)for(int k=0;k<6;k++) adjmat[v][nb[v][k]>>3]|=1<<(nb[v][k]&7);
  for(int i=0;i<N;i++){rv1[i]=(unsigned int)(rnd()>>16);rv2[i]=(unsigned int)(rnd()>>16);}
  int B0=B<N?N:B;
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
    if((double)(clock()-start)/CLOCKS_PER_SEC>tlimit) break;
    if(L>bestlen){bestlen=L; memcpy(bestpath,beam[0].A+beam[0].lo,L*sizeof(unsigned short)); save_best();}
    hn=0;
    for(int i=0;i<nb_;i++){
      St*s=&beam[i];
      for(int side=0;side<2;side++){
        int h= side? s->A[s->lo] : s->A[s->hi];
        for(int k=0;k<6;k++){
          int u=nb[h][k];
          if(s->pos[u]>=0) continue;
          if(s->cnt[u]!=1) continue;
          int pn; score_cand(s,side,u,&pn);
          int best=0;
          for(int r=0;r<R;r++){
            apply(s,scr,side,u,pn);
            int len=dive(scr,policy);
            if(len>best) best=len;
          }
          Ent e; e.sc=best*16+(int)(rnd()&15); e.pn=pn; e.par=i; e.side=side; e.u=u; e.h1=0; e.h2=0;
          hpush(e);
        }
      }
    }
    if(hn==0) break;
    qsort(hp,hn,sizeof(Ent),cmpEnt);
    int nb2=0;
    for(int i=0;i<hn&&nb2<B;i++){
      Ent*e=&hp[i];
      apply(&beam[e->par],&nbeam[nb2],e->side,e->u,e->pn);
      nb2++;
    }
    memcpy(beam,nbeam,sizeof(St)*(size_t)nb2);
    nb_=nb2; L++;
    if((L%10)==0) fprintf(stderr,"L=%d t=%.2f\n",L,(double)(clock()-start)/CLOCKS_PER_SEC);
  }
  printf("BEST %d\n",bestlen);
  return 0;
}
