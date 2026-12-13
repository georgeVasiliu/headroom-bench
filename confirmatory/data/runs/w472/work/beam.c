#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define N 47
#define NC (N*N)
#define MAXSH 8
#define HTBITS 21
#define HTSIZE (1u<<HTBITS)
#define MAXB 40000

static int shapes[MAXSH][7][2]; static int nsh;

typedef struct { uint64_t r[4]; int holes; } St;

static St *cur, *nxt;
static int ncur, nnxt;
static int BEAM;
static int MAXHOLES;

/* hash table */
static St *ht; static int *htholes; static uint32_t *htstamp; static uint32_t stamp=0;
static int *used; static int nused;

/* history for reconstruction */
static int **hist_par; static signed char **hist_choice;

static inline uint64_t mix(uint64_t h,uint64_t v){ h^=v+0x9E3779B97F4A7C15ULL+(h<<6)+(h>>2); return h; }

static void norm7(int c[7][2]){
  int mx=999,my=999;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(c[b][0]<c[a][0]||(c[b][0]==c[a][0]&&c[b][1]<c[a][1])){int t0=c[a][0],t1=c[a][1];c[a][0]=c[b][0];c[a][1]=c[b][1];c[b][0]=t0;c[b][1]=t1;}
}
/* shift so that row-major-first cell is (0,0) */
static void norm_first(int c[7][2]){
  int mdy=999; for(int i=0;i<7;i++) if(c[i][1]<mdy)mdy=c[i][1];
  int mdx=999; for(int i=0;i<7;i++) if(c[i][1]==mdy && c[i][0]<mdx)mdx=c[i][0];
  for(int i=0;i<7;i++){c[i][0]-=mdx;c[i][1]-=mdy;}
}
static void build(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur2[7][2],tmp[7][2]; nsh=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
    for(int k=0;k<r;k++)for(int i=0;i<7;i++){int x=cur2[i][0],y=cur2[i][1];cur2[i][0]=y;cur2[i][1]=-x;}
    for(int f=0;f<2;f++){
      for(int i=0;i<7;i++){tmp[i][0]= f?-cur2[i][0]:cur2[i][0]; tmp[i][1]=cur2[i][1];}
      norm7(tmp);
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=tmp[i][0]||shapes[s][i][1]!=tmp[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[nsh][i][0]=tmp[i][0];shapes[nsh][i][1]=tmp[i][1];}nsh++;}
    }
  }
  for(int s=0;s<nsh;s++) norm_first(shapes[s]);
}
static int cmp_holes(const void*a,const void*b){ const St*x=a,*y=b; return x->holes-y->holes; }

static int bucket_cnt[64][200];

int main(int argc,char**argv){
  build();
  BEAM=atoi(argv[1]); MAXHOLES=atoi(argv[2]);
  const char*outf = argc>3?argv[3]:"/work/beam_out.txt";
  int order = argc>4?atoi(argv[4]):0;   /* 0: prefer more coverage, 1: random-ish */
  unsigned long long rs = 12345+order*7919;
  cur=malloc(sizeof(St)*(MAXB+2)); nxt=malloc(sizeof(St)*(MAXB+2));
  if(!cur||!nxt){printf("alloc fail\n");return 1;}
  ht=malloc(sizeof(St)*HTSIZE); htholes=malloc(sizeof(int)*HTSIZE); htstamp=calloc(HTSIZE,sizeof(uint32_t));
  used=malloc(sizeof(int)*HTSIZE);
  hist_par=malloc(sizeof(int*)*NC); hist_choice=malloc(sizeof(signed char*)*NC);
  for(int i=0;i<NC;i++){hist_par[i]=malloc(sizeof(int)*BEAM); hist_choice[i]=malloc(sizeof(signed char)*BEAM);}
  ncur=1; cur[0].r[0]=cur[0].r[1]=cur[0].r[2]=cur[0].r[3]=0; cur[0].holes=0;
  for(int i=0;i<NC;i++){
    int x=i%N, y=i/N;
    stamp++; nused=0; nnxt=0;
    for(int si=0;si<ncur;si++){
      St *s=&cur[si];
      if((s->r[0]>>x)&1){ /* already covered */
        /* find slot */
        uint64_t h=mix(mix(mix(mix(0,s->r[0]),s->r[1]),s->r[2]),s->r[3]);
        uint32_t idx=h&(HTSIZE-1);
        int found=-1;
        while(1){
          if(htstamp[idx]!=stamp){ htstamp[idx]=stamp; ht[idx]=*s; htholes[idx]=s->holes; used[nused++]=idx; found=idx; break; }
          if(ht[idx].r[0]==s->r[0]&&ht[idx].r[1]==s->r[1]&&ht[idx].r[2]==s->r[2]&&ht[idx].r[3]==s->r[3]){ if(s->holes<htholes[idx])htholes[idx]=s->holes; found=idx; break; }
          idx=(idx+1)&(HTSIZE-1);
        }
        (void)found;
        continue;
      }
      /* branch over shapes anchored here */
      for(int sh=0;sh<nsh;sh++){
        int ok=1; uint64_t mr[4]={0,0,0,0};
        for(int j=0;j<7;j++){
          int cx=x+shapes[sh][j][0], cy=y+shapes[sh][j][1];
          if(cx<0||cx>=N||cy>=N){ok=0;break;}
          int dy=cy-y;
          if(dy==0 && cx<=x){ok=0;break;}
          mr[dy]|=1ULL<<cx;
        }
        if(!ok)continue;
        if((s->r[0]&mr[0])||(s->r[1]&mr[1])||(s->r[2]&mr[2])||(s->r[3]&mr[3]))continue;
        St ns=s[0];
        ns.r[0]|=mr[0]; ns.r[1]|=mr[1]; ns.r[2]|=mr[2]; ns.r[3]|=mr[3];
        ns.r[0]&=~(1ULL<<x);
        uint64_t h=mix(mix(mix(mix(0,ns.r[0]),ns.r[1]),ns.r[2]),ns.r[3]);
        uint32_t idx=h&(HTSIZE-1);
        while(1){
          if(htstamp[idx]!=stamp){ htstamp[idx]=stamp; ht[idx]=ns; htholes[idx]=ns.holes; used[nused++]=idx; break; }
          if(ht[idx].r[0]==ns.r[0]&&ht[idx].r[1]==ns.r[1]&&ht[idx].r[2]==ns.r[2]&&ht[idx].r[3]==ns.r[3]){ if(ns.holes<htholes[idx])htholes[idx]=ns.holes; break; }
          idx=(idx+1)&(HTSIZE-1);
        }
      }
      /* hole branch */
      if(s->holes<MAXHOLES){
        St ns=s[0]; ns.holes++; ns.r[0]&=~(1ULL<<x);
        uint64_t h=mix(mix(mix(mix(0,ns.r[0]),ns.r[1]),ns.r[2]),ns.r[3]);
        uint32_t idx=h&(HTSIZE-1);
        while(1){
          if(htstamp[idx]!=stamp){ htstamp[idx]=stamp; ht[idx]=ns; htholes[idx]=ns.holes; used[nused++]=idx; break; }
          if(ht[idx].r[0]==ns.r[0]&&ht[idx].r[1]==ns.r[1]&&ht[idx].r[2]==ns.r[2]&&ht[idx].r[3]==ns.r[3]){ if(ns.holes<htholes[idx])htholes[idx]=ns.holes; break; }
          idx=(idx+1)&(HTSIZE-1);
        }
      }
    }
    /* gather + select top BEAM by (holes, then more coverage) */
    memset(bucket_cnt,0,sizeof(bucket_cnt));
    for(int k=0;k<nused;k++){
      int idx=used[k];
      int hh=htholes[idx];
      if(hh>MAXHOLES||hh>63)continue;
      int cov=__builtin_popcountll(ht[idx].r[1])+__builtin_popcountll(ht[idx].r[2])+__builtin_popcountll(ht[idx].r[3]);
      bucket_cnt[hh][cov>199?199:cov]++;
    }
    int tot=0;
    for(int hh=0;hh<=MAXHOLES;hh++)for(int c=199;c>=0;c--) tot+=bucket_cnt[hh][c];
    /* choose threshold: iterate in order (holes asc, cov desc) taking first BEAM */
    /* second pass: fill */
    memset(bucket_cnt,0,sizeof(bucket_cnt));
    int taken=0;
    /* we do a single pass collecting in order */
    {
      /* build counts again then walk */
      for(int k=0;k<nused;k++){
        int idx=used[k]; int hh=htholes[idx]; if(hh>MAXHOLES||hh>63)continue;
        int cov=__builtin_popcountll(ht[idx].r[1])+__builtin_popcountll(ht[idx].r[2])+__builtin_popcountll(ht[idx].r[3]);
        bucket_cnt[hh][cov>199?199:cov]++;
      }
      /* we need to output in that order; do nested loops over buckets */
      int stop=0;
      for(int hh=0;hh<=MAXHOLES&&!stop;hh++)for(int c=199;c>=0&&!stop;c--){
        if(!bucket_cnt[hh][c])continue;
        for(int k=0;k<nused&&!stop;k++){
          int idx=used[k]; if(htholes[idx]!=hh)continue;
          int cov=__builtin_popcountll(ht[idx].r[1])+__builtin_popcountll(ht[idx].r[2])+__builtin_popcountll(ht[idx].r[3]);
          if((cov>199?199:cov)!=c)continue;
          if(taken<BEAM){ nxt[taken]=ht[idx]; taken++; }
          else {stop=1;break;}
        }
      }
    }
    nnxt=taken;
    /* swap */
    St *t=cur; cur=nxt; nxt=t; ncur=nnxt;
    if(ncur==0){ printf("died at %d\n",i); return 1; }
    if(i%400==0) fprintf(stderr,"i=%d ncur=%d\n",i,ncur);
  }
  /* final: min holes */
  int besth=1<<30; for(int i=0;i<ncur;i++) if(cur[i].holes<besth)besth=cur[i].holes;
  printf("final states %d minholes %d pieces %d\n",ncur,besth,(NC-besth)/7);
  return 0;
}
