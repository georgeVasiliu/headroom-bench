#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

/* generic exact-cover tiler for the heptomino P, with up to H holes allowed */

static int R, C;
static uint64_t board[64];
static uint64_t fullmask;

typedef struct { int r[7], c[7]; } Pl;

static Pl *pls; static int npl;
static int *bstart; static int *bitems; /* CSR by first cell */
static int *order; /* shuffled order buffer */

static int PIECE[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int H; /* holes allowed */
static int nodes;
static clock_t tlimit;
static int timedout;

static int stack_pl[400]; static int sp;
static int holes_c[10]; static int nholes;

static int best_n = -1;
static int best_pl[400]; static int best_np;
static int best_hole[10][2]; static int best_nh;
static int found_solution = 0;

/* random state */
static uint64_t rngstate = 12345;
static uint64_t rnd(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static void gen_placements(void){
  /* 8 orientations */
  int shapes[8][7][2]; int ns=0;
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PIECE[i][0];cur[i][1]=PIECE[i][1];}
  for(int t=0;t<4;t++){
    for(int refl=0;refl<2;refl++){
      int s[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0], y=cur[i][1]; if(refl) x=-x; s[i][0]=x; s[i][1]=y; }
      /* normalize */
      int mx=1<<30,my=1<<30;
      for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
      for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
      /* dedupe */
      int dup=0;
      for(int k=0;k<ns;k++){
        int same=1;
        /* compare as sets: sort-free compare both ways */
        for(int i=0;i<7&&same;i++){
          int f=0; for(int j=0;j<7;j++) if(shapes[k][j][0]==s[i][0]&&shapes[k][j][1]==s[i][1]){f=1;break;}
          if(!f) same=0;
        }
        if(same){dup=1;break;}
      }
      if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];} ns++; }
    }
    /* rotate 90: (x,y)->(y,-x) */
    int nxt[7][2];
    for(int i=0;i<7;i++){ nxt[i][0]=cur[i][1]; nxt[i][1]=-cur[i][0]; }
    memcpy(cur,nxt,sizeof(cur));
  }
  /* count placements */
  int cap = ns*R*C;
  pls = malloc(sizeof(Pl)*cap);
  npl=0;
  for(int k=0;k<ns;k++){
    int h=0,w=0;
    for(int i=0;i<7;i++){ if(shapes[k][i][0]>w)w=shapes[k][i][0]; if(shapes[k][i][1]>h)h=shapes[k][i][1]; }
    for(int r=0;r+h<R;r++) for(int c=0;c+w<C;c++){
      Pl *p=&pls[npl];
      for(int i=0;i<7;i++){ p->r[i]=r+shapes[k][i][1]; p->c[i]=c+shapes[k][i][0]; }
      npl++;
    }
  }
  /* CSR by first cell */
  int ncell=R*C;
  int *cnt=calloc(ncell+1,sizeof(int));
  int *first=malloc(sizeof(int)*npl);
  for(int i=0;i<npl;i++){
    int mn=1<<30;
    for(int j=0;j<7;j++){ int id=pls[i].r[j]*C+pls[i].c[j]; if(id<mn)mn=id; }
    first[i]=mn; cnt[mn]++;
  }
  bstart=malloc(sizeof(int)*(ncell+1));
  int s=0; for(int i=0;i<ncell;i++){ bstart[i]=s; s+=cnt[i]; } bstart[ncell]=s;
  bitems=malloc(sizeof(int)*npl);
  int *fill=calloc(ncell+1,sizeof(int));
  for(int i=0;i<npl;i++){ int m=first[i]; bitems[bstart[m]+fill[m]++]=i; }
  free(cnt); free(fill); free(first);
  order=malloc(sizeof(int)*npl);
  fprintf(stderr,"orientations %d placements %d\n",ns,npl);
}

static int hole_allowed(int r,int c){ (void)r;(void)c; return 1; }

static void record(void){
  best_np=sp; memcpy(best_pl,stack_pl,sizeof(int)*sp);
  best_nh=nholes; for(int i=0;i<nholes;i++){ best_hole[i][0]=holes_c[i]/C; best_hole[i][1]=holes_c[i]%C; }
  found_solution=1;
}

static int dfs(int holesLeft){
  if((++nodes & 2047)==0){ if(clock()>tlimit){ timedout=1; return 0; } }
  int i=-1;
  for(int r=0;r<R;r++){ uint64_t m = (~board[r]) & fullmask; if(m){ i = r*C + __builtin_ctzll(m); break; } }
  if(i<0){ record(); return 1; }
  int r0=i/C, c0=i%C;
  int lo=bstart[i], hi=bstart[i+1];
  for(int t=lo;t<hi;t++){
    int pi=bitems[order[t]];
    Pl *p=&pls[pi];
    int ok=1;
    for(int j=0;j<7;j++){ if(board[p->r[j]] & (1ULL<<p->c[j])){ ok=0; break; } }
    if(!ok) continue;
    for(int j=0;j<7;j++) board[p->r[j]] |= (1ULL<<p->c[j]);
    stack_pl[sp++]=pi;
    int res=dfs(holesLeft);
    sp--;
    for(int j=0;j<7;j++) board[p->r[j]] &= ~(1ULL<<p->c[j]);
    if(res) return 1;
    if(timedout) return 0;
  }
  if(holesLeft>0 && hole_allowed(r0,c0)){
    board[r0] |= (1ULL<<c0); holes_c[nholes++]=i;
    int res=dfs(holesLeft-1);
    nholes--; board[r0] &= ~(1ULL<<c0);
    if(res) return 1;
    if(timedout) return 0;
  }
  return 0;
}

int main(int argc,char**argv){
  R=atoi(argv[1]); C=atoi(argv[2]); H=atoi(argv[3]);
  double tlim = argc>4? atof(argv[4]) : 10.0;
  int seed = argc>5? atoi(argv[5]) : 1;
  const char *out = argc>6? argv[6] : "out.txt";
  if(argc>7) rngstate = strtoull(argv[7],0,10);
  fullmask = (C==64)? ~0ULL : ((1ULL<<C)-1);
  gen_placements();
  tlimit = clock() + (clock_t)(tlim*CLOCKS_PER_SEC);
  for(int i=0;i<npl;i++) order[i]=i;
  /* shuffle buckets */
  for(int c=0;c<R*C;c++){ int lo=bstart[c], hi=bstart[c+1]; for(int t=hi-1;t>lo;t--){ int k=lo+ (int)(rnd()%(uint64_t)(t-lo+1)); int tmp=order[t]; order[t]=order[k]; order[k]=tmp; } }
  memset(board,0,sizeof(board));
  sp=0; nholes=0; nodes=0; timedout=0;
  (void)seed;
  int ok=dfs(H);
  fprintf(stderr,"nodes=%d found=%d np=%d nh=%d\n",nodes,ok,best_np,best_nh);
  if(found_solution){
    FILE*f=fopen(out,"w");
    for(int i=0;i<best_np;i++){
      Pl*p=&pls[best_pl[i]];
      for(int j=0;j<7;j++){ fprintf(f,"%d %d ",p->c[j],p->r[j]); }
      fprintf(f,"\n");
    }
    fclose(f);
    printf("SOLVED np=%d holes=%d\n",best_np,best_nh);
  } else printf("NOSOL nodes=%d\n",nodes);
  return 0;
}
