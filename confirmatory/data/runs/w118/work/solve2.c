#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int R,C; static uint64_t board[64]; static uint64_t fullmask;
typedef struct{int r[7],c[7];}Pl;
static Pl*pls; static int npl; static int*bstart,*bitems,*order;
static int PIECE[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static long nodes; static long nodelimit; static clock_t tlimit; static int stop;
static int stack_pl[3000]; static int sp;
static int best=-1; static int pre=0; static uint64_t preboard[64]; static int best_pl[3000];
static int empties;
static uint64_t rng=88172645463325252ULL;
static inline uint64_t rnd(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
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
  order=malloc(sizeof(int)*npl);
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<best;i++){Pl*p=&pls[best_pl[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d ",p->c[j],p->r[j]);fprintf(f,"\n");}
  fclose(f);
}
static void dfs(int holes){
  if(sp>best){best=sp;memcpy(best_pl,stack_pl,sizeof(int)*sp);}
  if(sp+(holes+empties)/7<=best)return;
  if((++nodes&4095)==0&&(clock()>tlimit||nodes>nodelimit)){stop=1;return;}
  if(nodes>nodelimit){stop=1;return;}
  int i=-1;
  for(int r=0;r<R;r++){uint64_t m=(~board[r])&fullmask;if(m){i=r*C+__builtin_ctzll(m);break;}}
  if(i<0)return;
  for(int t=bstart[i];t<bstart[i+1];t++){
    Pl*p=&pls[bitems[order[t]]];int ok=1;
    for(int j=0;j<7;j++)if(board[p->r[j]]&(1ULL<<p->c[j])){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)board[p->r[j]]|=(1ULL<<p->c[j]);
    empties-=7;stack_pl[sp++]=bitems[order[t]];
    dfs(holes);sp--;empties+=7;
    for(int j=0;j<7;j++)board[p->r[j]]&=~(1ULL<<p->c[j]);
    if(stop)return;
  }
  if(holes>0){board[i/C]|=(1ULL<<(i%C));empties--;dfs(holes-1);empties++;board[i/C]&=~(1ULL<<(i%C));}
}
int main(int argc,char**argv){
  R=atoi(argv[1]);C=atoi(argv[2]);double tl=atof(argv[3]);
  long perrun=atol(argv[4]); const char*out=argv[5];
  if(argc>6)rng=strtoull(argv[6],0,10);
  fullmask=(C>=64)?~0ULL:((1ULL<<C)-1);
  gen();
  {FILE*pf=fopen(getenv("PREFILE"),"r"); int v[14];
   while(1){int n=0,t;
     while(n<14 && fscanf(pf,"%d",&t)==1){v[n++]=t;}
     if(n<14)break;
     int tr[7],tc[7]; for(int i=0;i<7;i++){tc[i]=v[2*i];tr[i]=v[2*i+1];}
     int found=-1;
     for(int i=0;i<npl&&found<0;i++){int match=1;
       for(int a=0;a<7;a++){int f=0;for(int b=0;b<7;b++)if(pls[i].r[b]==tr[a]&&pls[i].c[b]==tc[a]){f=1;break;}if(!f){match=0;break;}}
       if(match)found=i;}
     if(found<0){fprintf(stderr,"prefill piece not found\n");exit(1);}
     for(int a=0;a<7;a++)board[pls[found].r[a]]|=(1ULL<<pls[found].c[a]);
     stack_pl[sp++]=found;
   }
   fclose(pf); pre=sp; best=sp; memcpy(best_pl,stack_pl,sizeof(int)*sp);
   fprintf(stderr,"prefilled %d\n",pre);
  }
  memcpy(preboard,board,sizeof(board));
  tlimit=clock()+(clock_t)(tl*CLOCKS_PER_SEC);
  int restarts=0;
  while(clock()<tlimit){
    restarts++;
    for(int i=0;i<npl;i++)order[i]=i;
    for(int c=0;c<R*C;c++){int lo=bstart[c],hi=bstart[c+1];for(int t=hi-1;t>lo;t--){int k=lo+(int)(rnd()%(uint64_t)(t-lo+1));int tmp=order[t];order[t]=order[k];order[k]=tmp;}}
    memcpy(board,preboard,sizeof(board));sp=pre;empties=R*C-7*pre;stop=0;nodes=0;nodelimit=perrun;
    dfs(R*C);
    if(best>=0)save(out);
  }
  fprintf(stderr,"best=%d restarts=%d\n",best,restarts);
  printf("%d\n",best);
  return 0;
}
