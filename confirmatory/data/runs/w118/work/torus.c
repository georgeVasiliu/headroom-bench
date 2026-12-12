#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int R,C; static uint64_t board[64]; static uint64_t fullmask;
typedef struct{int r[7],c[7];}Pl;
static Pl*pls; static int npl; static int*bstart,*bitems;
static int PIECE[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static long nodes; static long nodelimit; static clock_t tlimit; static int stop,solved;
static int stack_pl[3000]; static int sp; static int sol_pl[3000]; static int sol_n;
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
  pls=malloc(sizeof(Pl)*(size_t)ns*R*C);npl=0;
  for(int k=0;k<ns;k++)for(int r=0;r<R;r++)for(int c=0;c<C;c++){
    Pl*p=&pls[npl];for(int i=0;i<7;i++){p->r[i]=((r+shapes[k][i][1])%R+R)%R;p->c[i]=((c+shapes[k][i][0])%C+C)%C;}npl++;
  }
  int ncell=R*C;int*cnt=calloc(ncell+1,sizeof(int));int*first=malloc(sizeof(int)*npl);
  for(int i=0;i<npl;i++){int mn=1<<30;for(int j=0;j<7;j++){int id=pls[i].r[j]*C+pls[i].c[j];if(id<mn)mn=id;}first[i]=mn;cnt[mn]++;}
  bstart=malloc(sizeof(int)*(ncell+1));int s=0;for(int i=0;i<ncell;i++){bstart[i]=s;s+=cnt[i];}bstart[ncell]=s;
  bitems=malloc(sizeof(int)*npl);int*fill=calloc(ncell+1,sizeof(int));
  for(int i=0;i<npl;i++){int m=first[i];bitems[bstart[m]+fill[m]++]=i;}
  free(cnt);free(fill);free(first);
}
static void dfs(void){
  if((++nodes&4095)==0&&(clock()>tlimit||nodes>nodelimit)){stop=1;return;}
  int i=-1;
  for(int r=0;r<R;r++){uint64_t m=(~board[r])&fullmask;if(m){i=r*C+__builtin_ctzll(m);break;}}
  if(i<0){solved=1;sol_n=sp;memcpy(sol_pl,stack_pl,sizeof(int)*sp);return;}
  for(int t=bstart[i];t<bstart[i+1];t++){
    Pl*p=&pls[bitems[t]];int ok=1;
    for(int j=0;j<7;j++)if(board[p->r[j]]&(1ULL<<p->c[j])){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)board[p->r[j]]|=(1ULL<<p->c[j]);
    stack_pl[sp++]=bitems[t];
    dfs();sp--;
    for(int j=0;j<7;j++)board[p->r[j]]&=~(1ULL<<p->c[j]);
    if(stop||solved)return;
  }
}
int main(int argc,char**argv){
  R=atoi(argv[1]);C=atoi(argv[2]);double tl=atof(argv[3]);
  fullmask=(C>=64)?~0ULL:((1ULL<<C)-1);
  gen();tlimit=clock()+(clock_t)(tl*CLOCKS_PER_SEC);
  memset(board,0,sizeof(board));sp=0;stop=0;solved=0;nodes=0;nodelimit=50000000L;
  dfs();
  printf("%dx%d: solved=%d nodes=%ld\n",R,C,solved,nodes);
  if(solved){FILE*f=fopen(argv[4],"w");for(int i=0;i<sol_n;i++){Pl*p=&pls[sol_pl[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p->c[j],p->r[j]);fprintf(f,"\n");}fclose(f);}
  return 0;
}
