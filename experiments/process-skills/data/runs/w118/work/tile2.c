#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int R, C; static uint64_t board[64]; static uint64_t fullmask;
typedef struct { int r[7], c[7]; } Pl;
static Pl *pls; static int npl;
static int *bstart, *bitems, *order;
static int PIECE[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int H; static long nodes; static long nodelimit; static clock_t tlimit; static int stop;
static int stack_pl[400]; static int sp;
static int holes_c[16]; static int nholes;
static int best_np=-1; static int best_pl[400]; static int best_nh; static int best_hole[16];
static int solved=0;
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

static void gen_placements(void){
  int shapes[8][7][2]; int ns=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PIECE[i][0];cur[i][1]=PIECE[i][1];}
  for(int t=0;t<4;t++){
    for(int refl=0;refl<2;refl++){
      int s[7][2];
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(refl)x=-x; s[i][0]=x;s[i][1]=y;}
      int mx=1<<30,my=1<<30;
      for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
      int dup=0;
      for(int k=0;k<ns;k++){int same=1;
        for(int i=0;i<7&&same;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==s[i][0]&&shapes[k][j][1]==s[i][1]){f=1;break;} if(!f)same=0;}
        if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nxt[7][2]; for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];} memcpy(cur,nxt,sizeof(cur));
  }
  pls=malloc(sizeof(Pl)*ns*R*C); npl=0;
  for(int k=0;k<ns;k++){
    int h=0,w=0; for(int i=0;i<7;i++){if(shapes[k][i][0]>w)w=shapes[k][i][0]; if(shapes[k][i][1]>h)h=shapes[k][i][1];}
    for(int r=0;r+h<R;r++)for(int c=0;c+w<C;c++){
      Pl*p=&pls[npl]; for(int i=0;i<7;i++){p->r[i]=r+shapes[k][i][1];p->c[i]=c+shapes[k][i][0];} npl++;
    }
  }
  int ncell=R*C; int*cnt=calloc(ncell+1,sizeof(int)); int*first=malloc(sizeof(int)*npl);
  for(int i=0;i<npl;i++){int mn=1<<30;for(int j=0;j<7;j++){int id=pls[i].r[j]*C+pls[i].c[j];if(id<mn)mn=id;} first[i]=mn;cnt[mn]++;}
  bstart=malloc(sizeof(int)*(ncell+1)); int s=0;
  for(int i=0;i<ncell;i++){bstart[i]=s;s+=cnt[i];} bstart[ncell]=s;
  bitems=malloc(sizeof(int)*npl); int*fill=calloc(ncell+1,sizeof(int));
  for(int i=0;i<npl;i++){int m=first[i];bitems[bstart[m]+fill[m]++]=i;}
  free(cnt);free(fill);free(first); order=malloc(sizeof(int)*npl);
}

static void record(void){
  best_np=sp; memcpy(best_pl,stack_pl,sizeof(int)*sp); best_nh=nholes;
  memcpy(best_hole,holes_c,sizeof(int)*nholes);
}

static int dfs(int holesLeft){
  if(sp>best_np) record();
  if((++nodes)>nodelimit){stop=1;return 0;}
  if((nodes&1023)==0 && clock()>tlimit){stop=1;return 0;}
  int i=-1;
  for(int r=0;r<R;r++){uint64_t m=(~board[r])&fullmask; if(m){i=r*C+__builtin_ctzll(m);break;}}
  if(i<0){ record(); solved=1; return 1; }
  int lo=bstart[i],hi=bstart[i+1];
  for(int t=lo;t<hi;t++){
    int pi=bitems[order[t]]; Pl*p=&pls[pi]; int ok=1;
    for(int j=0;j<7;j++){if(board[p->r[j]]&(1ULL<<p->c[j])){ok=0;break;}}
    if(!ok)continue;
    for(int j=0;j<7;j++) board[p->r[j]]|=(1ULL<<p->c[j]);
    stack_pl[sp++]=pi;
    int res=dfs(holesLeft);
    sp--; for(int j=0;j<7;j++) board[p->r[j]]&=~(1ULL<<p->c[j]);
    if(res)return 1; if(stop)return 0;
  }
  if(holesLeft>0){
    board[i/C]|=(1ULL<<(i%C)); holes_c[nholes++]=i;
    int res=dfs(holesLeft-1);
    nholes--; board[i/C]&=~(1ULL<<(i%C));
    if(res)return 1; if(stop)return 0;
  }
  return 0;
}

static void save(const char*out){
  FILE*f=fopen(out,"w");
  for(int i=0;i<best_np;i++){Pl*p=&pls[best_pl[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p->c[j],p->r[j]);fprintf(f,"\n");}
  fclose(f);
}

int main(int argc,char**argv){
  R=atoi(argv[1]);C=atoi(argv[2]);H=atoi(argv[3]);
  double tlim=argc>4?atof(argv[4]):10.0;
  const char*out=argc>5?argv[5]:"out.txt";
  if(argc>6) rngstate=strtoull(argv[6],0,10);
  fullmask=(C>=64)?~0ULL:((1ULL<<C)-1);
  gen_placements();
  clock_t t0=clock(); tlimit=t0+(clock_t)(tlim*CLOCKS_PER_SEC);
  fprintf(stderr,"placements %d\n",npl);
  int restarts=0;
  while(clock()<=tlimit && !solved){
    restarts++;
    for(int i=0;i<npl;i++)order[i]=i;
    for(int c=0;c<R*C;c++){int lo=bstart[c],hi=bstart[c+1];for(int t=hi-1;t>lo;t--){int k=lo+(int)(rnd()%(uint64_t)(t-lo+1));int tmp=order[t];order[t]=order[k];order[k]=tmp;}}
    memset(board,0,sizeof(board)); sp=0; nholes=0; stop=0;
    nodes=0; nodelimit=200000;
    dfs(H);
    fprintf(stderr,"restart %d nodes %ld best %d nh %d solved %d\n",restarts,nodes,best_np,best_nh,solved);
  }
  save(out);
  printf("best %d holes %d restarts %d solved %d\n",best_np,best_nh,restarts,solved);
  return 0;
}
