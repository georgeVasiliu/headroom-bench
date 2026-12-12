#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define NB 8
static int nb[N][6];
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }

static unsigned long long rng_state = 0x9E3779B97F4A7C15ULL;
static inline unsigned long long rnd(){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

static double elapsed(){ return (double)clock()/CLOCKS_PER_SEC; }

#define MAXK 20000
typedef struct { unsigned long long b[NB]; } Bits;
static inline int bget(const Bits*b,int v){ return (b->b[v>>6]>>(v&63))&1; }
static inline void bset(Bits*b,int v){ b->b[v>>6]|=1ULL<<(v&63); }

/* beam entry */
typedef struct {
    int len;
    int lo, hi;          /* indices into p */
    int p[1024];         /* path in [lo,hi] */
    Bits in;
} Ent;

static Ent beam[MAXK], beam2[MAXK];
/* children buffer */
typedef struct { Bits in; int score; int par; int v; int atlow; int len; } Child;
static Child *ch;

static int bestlen=0, bestpath[N];
static void save_best(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
    fclose(f);
}
static void record(Ent*e){
    if(e->len>bestlen){
        bestlen=e->len;
        for(int i=e->lo;i<=e->hi;i++) bestpath[i-e->lo]=e->p[i];
        save_best("best.txt");
    }
}

static inline int cntext(const Bits*in,int a,int b){
    /* number of valid extensions at end a (other end b) */
    int c=0;
    for(int k=0;k<6;k++){
        int w=nb[a][k];
        if(bget(in,w)) continue;
        int good=1;
        for(int j=0;j<6;j++){ int u=nb[w][j]; if(u==a) continue; if(bget(in,u)){good=0;break;} }
        if(good) c++;
    }
    return c;
}

int main(int argc,char**argv){
    int nx=7,ny=8,nz=9;
    for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
        int v=vid(x,y,z); int c=0;
        nb[v][c++]=vid((x+1)%nx,y,z);
        nb[v][c++]=vid((x+nx-1)%nx,y,z);
        nb[v][c++]=vid(x,(y+1)%ny,z);
        nb[v][c++]=vid(x,(y+ny-1)%ny,z);
        nb[v][c++]=vid(x,y,(z+1)%nz);
        nb[v][c++]=vid(x,y,(z+nz-1)%nz);
    }
    int K = (argc>1)?atoi(argv[1]):3000;
    double limit=(argc>2)?atof(argv[2]):5.0;
    int mode=(argc>3)?atoi(argv[3]):0;
    if(argc>4) rng_state=strtoull(argv[4],0,10)*6364136223846793005ULL+1442695040888963407ULL;
    if(K>MAXK)K=MAXK;
    double t0=elapsed();
    /* init: single vertex states - use several random starts? use all 504 starts if K allows */
    int nb0=0;
    for(int v=0;v<N && nb0<K;v++){
        Ent*e=&beam[nb0++];
        memset(e->in.b,0,sizeof(e->in.b)); bset(&e->in,v);
        e->len=1; e->lo=512; e->hi=512; e->p[512]=v;
    }
    int curK=nb0;
    ch=malloc(sizeof(Child)*MAXK*12);
    while(curK>0 && elapsed()-t0<limit){
        int nch=0;
        for(int i=0;i<curK;i++){
            Ent*e=&beam[i];
            record(e);
            int a=e->p[e->lo], b=e->p[e->hi];
            int cand[12],cl[12],nc=0;
            for(int k=0;k<6;k++){
                int w=nb[a][k]; if(bget(&e->in,w)) continue;
                int good=1; for(int j=0;j<6;j++){int u=nb[w][j]; if(u==a)continue; if(bget(&e->in,u)){good=0;break;}}
                if(good){cand[nc]=w;cl[nc]=1;nc++;}
            }
            if(e->len>1) for(int k=0;k<6;k++){
                int w=nb[b][k]; if(bget(&e->in,w)) continue;
                int good=1; for(int j=0;j<6;j++){int u=nb[w][j]; if(u==b)continue; if(bget(&e->in,u)){good=0;break;}}
                if(good){cand[nc]=w;cl[nc]=0;nc++;}
            }
            for(int t=0;t<nc;t++){
                Child*c=&ch[nch];
                c->in=e->in; bset(&c->in,cand[t]);
                c->par=i; c->v=cand[t]; c->atlow=cl[t]; c->len=e->len+1;
                /* score */
                int na,nb2;
                if(cl[t]){ na=cand[t]; nb2=b; } else { na=a; nb2=cand[t]; }
                int c1=cntext(&c->in,na,nb2), c2=cntext(&c->in,nb2,na);
                int sc;
                if(mode==0) sc=(c1+c2)*16 + ((c1<c2)?c1:c2)*8;
                else if(mode==1) sc=-(c1+c2)*16 - ((c1<c2)?c1:c2)*8;
                else if(mode==2) sc=((c1>0)+(c2>0))*1000 + (c1+c2);
                else sc=(c1+c2)*16 + ((c1<c2)?c1:c2)*8 + (int)(rnd()%7);
                c->score=sc;
                nch++;
            }
        }
        if(nch==0) break;
        /* select top K by score */
        int kk = nch<K?nch:K;
        /* simple partial selection: use full sort via qsort on indices */
        /* build index array */
        
        
        /* qsort comparator with globals */
        /* use insertion into a min-heap of size kk for speed */
        int *heap=malloc(sizeof(int)*kk); int hn=0;
        #define CMP(a,b) (ch[a].score < ch[b].score)
        for(int i=0;i<nch;i++){
            if(hn<kk){ /* push */ int j=hn++; heap[j]=i; while(j>0){int p=(j-1)/2; if(CMP(heap[p],heap[j])){int t=heap[p];heap[p]=heap[j];heap[j]=t;j=p;} else break;} }
            else { if(ch[i].score>ch[heap[0]].score){ heap[0]=i; int j=0; for(;;){int l=2*j+1,r=l+1,m=j; if(l<hn&&CMP(heap[m],heap[l]))m=l; if(r<hn&&CMP(heap[m],heap[r]))m=r; if(m==j)break; int t=heap[m];heap[m]=heap[j];heap[j]=t;j=m;} } }
        }
        /* materialize: heap contains top kk (unordered) */
        for(int i=0;i<kk;i++){
            Child*c=&ch[heap[i]];
            Ent*d=&beam2[i];
            Ent*e=&beam[c->par];
            memcpy(d->in.b,c->in.b,sizeof(Bits));
            d->len=c->len;
            int L=e->hi-e->lo+1;
            if(c->atlow){
                d->lo=e->lo-1; d->hi=e->hi;
                memcpy(&d->p[e->lo],&e->p[e->lo],L*sizeof(int));
                d->p[d->lo]=c->v;
            } else {
                d->lo=e->lo; d->hi=e->hi+1;
                memcpy(&d->p[e->lo],&e->p[e->lo],L*sizeof(int));
                d->p[d->hi]=c->v;
            }
            record(d);
        }
        free(heap);
        memcpy(beam,beam2,sizeof(Ent)*kk);
        curK=kk;
    }
    printf("bestlen=%d time=%.2f\n",bestlen,elapsed()-t0);
    return 0;
}
