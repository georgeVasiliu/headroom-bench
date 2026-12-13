#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int R,C; static uint64_t board[64]; static uint64_t fullmask;
typedef struct{int r[7],c[7];}Pl;
static Pl*pls; static int npl; static int*bstart,*bitems;
static int PIECE[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static long nodes; static clock_t tlimit; static int stop;
static int best=-1; static int stack_pl[2000]; static int sp;
static int best_pl[2000];
static void gen(void){
  int shapes[8][7][2];int ns=0;int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PIECE[i][0];cur[i][1]=PIECE[i][1];}
  for(int t=0;t<4;t++){
    for(int refl=0;refl<2;refl++){
      int s[7][2];
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];if(refl)x=-x;s[i][0]=x;s[i][1]=y;}
      int mx=1<<30,my=1<<30;
      for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
      int dup=0;
      for(int k=0;k<ns;k++){int same=1;for(int i=0;i<7&&same;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==s[i][0]&&shapes[k][j][1]==s[i][1]){f=1;break;}if(!f)same=0;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof(cur));
  }
  fprintf(stderr,"ns=%d\n",ns);
  pls=malloc(sizeof(Pl)*ns*R*C);npl=0;
  for(int k=0;k<ns;k++){
    int h=0,w=0;for(int i=0;i<7;i++){if(shapes[k][i][0]>w)w=shapes[k][i][0];if(shapes[k][i][1]>h)h=shapes[k][i][1];}
    for(int r=0;r+h<R;r++)for(int c=0;c+w<C;c++){Pl*p=&pls[npl];for(int i=0;i<7;i++){p->r[i]=r+shapes[k][i][1];p->c[i]=c+shapes[k][i][0];}npl++;}
  }
  int ncell=R*C;int*cnt=calloc(ncell+1,sizeof(int));int*first=malloc(sizeof(int)*npl);
  for(int i=0;i<npl;i++){int mn=1<<30;for(int j=0;j<7;j++){int id=pls[i].r[j]*C+pls[i].c[j];if(id<mn)mn=id;}first[i]=mn;cnt[mn]++;}
  bstart=malloc(sizeof(int)*(ncell+1));int s=0;for(int i=0;i<ncell;i++){bstart[i]=s;s+=cnt[i];}bstart[ncell]=s;
  bitems=malloc(sizeof(int)*npl);int*fill=calloc(ncell+1,sizeof(int));
  for(int i=0;i<npl;i++){int m=first[i];bitems[bstart[m]+fill[m]++]=i;}
  free(cnt);free(fill);free(first);
}
static int empties; static int maxdepth=0;
static void rec(void){best=sp;memcpy(best_pl,stack_pl,sizeof(int)*sp);}
static void dfs(int holes){
  
  if(sp>best)rec();
  if(sp+(holes+empties)/7<=best){ if(holes+empties>0 && sp+(holes+empties)/7<=best) return; }
  if((++nodes&1023)==0 && clock()>tlimit){stop=1;return;}
  if(nodes>200000000L){stop=1;return;}
  int i=-1;
  for(int r=0;r<R;r++){uint64_t m=(~board[r])&fullmask;if(m){i=r*C+__builtin_ctzll(m);break;}}
  if(i<0){if(sp>best)rec();return;}
  for(int t=bstart[i];t<bstart[i+1];t++){
    Pl*p=&pls[bitems[t]];int ok=1;
    for(int j=0;j<7;j++)if(board[p->r[j]]&(1ULL<<p->c[j])){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)board[p->r[j]]|=(1ULL<<p->c[j]);
    empties-=7;stack_pl[sp++]=bitems[t];
    dfs(holes);sp--;empties+=7;
    for(int j=0;j<7;j++)board[p->r[j]]&=~(1ULL<<p->c[j]);
    if(stop)return;
  }
  if(holes>0){board[i/C]|=(1ULL<<(i%C));empties--;dfs(holes-1);empties++;board[i/C]&=~(1ULL<<(i%C));}
}
int main(int argc,char**argv){
  R=atoi(argv[1]);C=atoi(argv[2]);double tl=argc>3?atof(argv[3]):5.0;
  const char*out=argc>4?argv[4]:"mp.txt";
  fullmask=(C>=64)?~0ULL:((1ULL<<C)-1);
  gen();tlimit=clock()+(clock_t)(tl*CLOCKS_PER_SEC);
  memset(board,0,sizeof(board));sp=0;empties=R*C;
  dfs(R*C);
  fprintf(stderr,"best=%d nodes=%ld maxdepth=%d\n",best,nodes,maxdepth);
  FILE*f=fopen(out,"w");
  for(int i=0;i<best;i++){Pl*p=&pls[best_pl[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p->c[j],p->r[j]);fprintf(f,"\n");}
  fclose(f);
  printf("best=%d nodes=%ld stop=%d\n",best,nodes,stop);
  return 0;
}
