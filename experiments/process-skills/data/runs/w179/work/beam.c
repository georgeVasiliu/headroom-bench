#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define MAXL 340
#define AW (2*MAXL+16)
#define OFF (MAXL+8)

int nb[N][6];
unsigned int rv1[N], rv2[N];
unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

typedef struct {
  unsigned short A[AW];
  short pos[N];
  unsigned char cnt[N];
  unsigned char ep[N];
  short lo, hi;
  unsigned int h1, h2;
  short p;
} St;

static int stamp[N]; static int stampver=1;

static inline int pot(const St*s, int w){
  if(s->pos[w]>=0) return 0;
  int c=s->cnt[w];
  if(c==0) return 1;
  if(c==1){
    for(int k=0;k<6;k++){ int x=nb[w][k]; if(s->pos[x]>=0) return s->ep[x]?1:0; }
  }
  return 0;
}

static inline void extend(const St*s, St*t, int side, int u){
  memcpy(t,s,sizeof(St));
  int h = side? s->A[s->lo] : s->A[s->hi];
  int aff[16]; int na=0;
  stampver++;
  stamp[u]=stampver; aff[na++]=u;
  for(int k=0;k<6;k++){ int w=nb[u][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;} }
  for(int k=0;k<6;k++){ int w=nb[h][k]; if(stamp[w]!=stampver){stamp[w]=stampver; aff[na++]=w;} }
  int oldp=0;
  for(int i=0;i<na;i++) oldp += pot(s, aff[i]);
  // apply
  if(side){ t->lo--; t->A[t->lo]=(unsigned short)u; t->pos[u]=t->lo; }
  else    { t->hi++; t->A[t->hi]=(unsigned short)u; t->pos[u]=t->hi; }
  t->ep[u]=1; t->ep[h]=0;
  for(int k=0;k<6;k++){ int w=nb[u][k]; t->cnt[w]++; }
  int newp=0;
  for(int i=0;i<na;i++) newp += pot(t, aff[i]);
  t->p = (short)(s->p + newp - oldp);
  t->h1 = s->h1 + rv1[u];
  t->h2 = s->h2 + rv2[u];
}

typedef struct { int sc; int idx; } Cand;
static int cmpCand(const void*a,const void*b){
  const Cand*x=(const Cand*)a, *y=(const Cand*)b;
  if(x->sc != y->sc) return y->sc - x->sc;
  return x->idx - y->idx;
}

/* hash table for dedupe */
#define HS 20
#define HZ (1<<HS)
unsigned long long *htab;
unsigned int *hver; unsigned int curver=1;

static int bestlen=0; unsigned short bestpath[MAXL];
static void save_best(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){ int v=(int)bestpath[i]; fprintf(f,"%d %d %d\n", v%7, (v/7)%8, v/56); }
  fclose(f);
}

int main(int argc,char**argv){
  int B = argc>1? atoi(argv[1]) : 300;
  double tlimit = argc>2? atof(argv[2]) : 20.0;
  if(argc>3) rs ^= (unsigned long long)atoll(argv[3])*0x9E3779B97F4A7C15ULL+7;
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v = x + 7*(y + 8*z);
    nb[v][0] = ((x+1)%7) + 7*(y+8*z);
    nb[v][1] = ((x+6)%7) + 7*(y+8*z);
    nb[v][2] = x + 7*(((y+1)%8)+8*z);
    nb[v][3] = x + 7*(((y+7)%8)+8*z);
    nb[v][4] = x + 7*(y+8*((z+1)%9));
    nb[v][5] = x + 7*(y+8*((z+8)%9));
  }
  for(int i=0;i<N;i++){ rv1[i]=(unsigned int)(rnd()>>16); rv2[i]=(unsigned int)(rnd()>>16); }
  htab = malloc(sizeof(unsigned long long)*HZ);
  hver = calloc(HZ,sizeof(unsigned int));
  memset(htab,0,sizeof(unsigned long long)*HZ);
  int B0 = B<N? N:B; int cap = B*10+64;
  St *beam = malloc(sizeof(St)*(size_t)B0);
  St *pool = malloc(sizeof(St)*cap);
  St *nbeam = malloc(sizeof(St)*(size_t)B0);
  Cand *cands = malloc(sizeof(Cand)*cap);
  clock_t start=clock();
  int nb_=0;
  for(int v=0;v<N;v++){
    St*s=&beam[nb_++];
    memset(s,0,sizeof(St));
    for(int i=0;i<N;i++) s->pos[i]=-1;
    s->lo=OFF; s->hi=OFF-1;
    s->hi++; s->A[s->hi]=(unsigned short)v; s->pos[v]=s->hi;
    s->ep[v]=1;
    for(int k=0;k<6;k++) s->cnt[nb[v][k]]++;
    s->p = N-1;
    s->h1=rv1[v]; s->h2=rv2[v];
  }
  int L=1;
  while(nb_>0){
    double el=(double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    if(L>bestlen){ bestlen=L; memcpy(bestpath, beam[0].A+beam[0].lo, L*sizeof(short)); save_best(); }
    int np=0;
    for(int i=0;i<nb_;i++){
      St*s=&beam[i];
      for(int side=0;side<2;side++){
        int h = side? s->A[s->lo] : s->A[s->hi];
        for(int k=0;k<6;k++){
          int u=nb[h][k];
          if(s->pos[u]>=0) continue;
          if(s->cnt[u]!=1) continue;
          if(np>=cap) goto full;
          extend(s,&pool[np],side,u);
          np++;
        }
      }
    }
full:
    if(np==0) break;
    for(int i=0;i<np;i++) cands[i].sc = pool[i].p*8 + (int)(rnd()&7), cands[i].idx=i;
    qsort(cands,np,sizeof(Cand),cmpCand);
    curver++;
    int nb2=0;
    for(int i=0;i<np && nb2<B;i++){
      St*s=&pool[cands[i].idx];
      unsigned long long key = ((unsigned long long)s->h1<<32)|s->h2;
      unsigned int slot=(unsigned int)((key*0x9E3779B97F4A7C15ULL)>>(64-HS));
      int dup=0;
      for(int probe=0;probe<8;probe++){
        unsigned int j=(slot+probe)&(HZ-1);
        if(hver[j]!=curver){ hver[j]=curver; htab[j]=key; break; }
        if(htab[j]==key){ dup=1; break; }
      }
      if(dup) continue;
      memcpy(&nbeam[nb2], s, sizeof(St));
      nb2++;
    }
    memcpy(beam,nbeam,sizeof(St)*nb2);
    nb_=nb2;
    L++;
    if((L&15)==0) fprintf(stderr,"L=%d beam=%d p=%d t=%.2f\n",L,nb_,beam[0].p,(double)(clock()-start)/CLOCKS_PER_SEC);
  }
  if(bestlen>0){ printf("BEST %d\n",bestlen); }
  return 0;
}
