#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,NC;
static int shp[8][7][2]; static int nsh=0;
#define MAXP 60000
static int pc[MAXP][7]; static int npl=0;
static int cstart[4000]; static int *clist;
static int occ[4000];
static long nodes, nodecap;
static unsigned long rngs=1234567;
static inline unsigned long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long)n); }

static void add_shape(int c[7][2]){
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
  for(i=0;i<7;i++)for(j=i+1;j<7;j++)
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
      int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}
  for(i=0;i<nsh;i++){ int s=1; for(j=0;j<7;j++) if(shp[i][j][0]!=c[j][0]||shp[i][j][1]!=c[j][1]) s=0;
    if(s) return; }
  for(j=0;j<7;j++){ shp[nsh][j][0]=c[j][0]; shp[nsh][j][1]=c[j][1]; } nsh++;
}
static void gen_shapes(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,k; memcpy(cur,base,sizeof(cur));
  for(k=0;k<4;k++){
    for(i=0;i<7;i++){ t[i][0]=cur[i][1]; t[i][1]=-cur[i][0]; } memcpy(cur,t,sizeof(cur)); add_shape(cur);
    for(i=0;i<7;i++){ t[i][0]=-cur[i][0]; t[i][1]=cur[i][1]; } add_shape(t);
  }
}
static void gen_places(){
  int s,i,dx,dy,w,h;
  for(s=0;s<nsh;s++){
    w=0;h=0; for(i=0;i<7;i++){ if(shp[s][i][0]>w)w=shp[s][i][0]; if(shp[s][i][1]>h)h=shp[s][i][1]; }
    for(dy=0;dy+h<H;dy++)for(dx=0;dx+w<W;dx++){
      for(i=0;i<7;i++) pc[npl][i]=(dy+shp[s][i][1])*W+(dx+shp[s][i][0]);
      npl++;
    }
  }
  memset(cstart,0,sizeof(int)*(NC+1));
  for(i=0;i<npl;i++)for(s=0;s<7;s++) cstart[pc[i][s]+1]++;
  for(i=0;i<NC;i++) cstart[i+1]+=cstart[i];
  clist=malloc(sizeof(int)*cstart[NC]);
  int *fill=malloc(sizeof(int)*NC); memcpy(fill,cstart,sizeof(int)*NC);
  for(i=0;i<npl;i++)for(s=0;s<7;s++) clist[fill[pc[i][s]]++]=i;
  free(fill);
}
static int sel[1000]; static int seln; static int firstfree;
static int dfs(int remaining){
  if(nodes++>nodecap) return 0;
  if(remaining==0) return 1;
  int c=firstfree;
  if(c>=NC) return 1;
  int a=cstart[c],b=cstart[c+1],nb=b-a;
  int st = rndi(nb);
  for(int k=0;k<nb;k++){
    int pi=clist[a+((st+k)%nb)]; int ok=1;
    for(int s=0;s<7;s++) if(occ[pc[pi][s]]>=0){ok=0;break;}
    if(!ok) continue;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=1;
    int saved=firstfree; while(firstfree<NC && occ[firstfree]>=0) firstfree++;
    if(dfs(remaining-7)){ sel[seln++]=pi; return 1; }
    firstfree=saved;
    for(int s=0;s<7;s++) occ[pc[pi][s]]=-1;
    if(nodes>nodecap) return 0;
  }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]);
  double tl = argc>3?atof(argv[3]):5.0;
  nodecap = argc>4?atol(argv[4]):2000000;
  NC=W*H;
  if(NC%7){ printf("%dx%d area not mult of 7\n",W,H); return 0; }
  gen_shapes(); gen_places();
  clock_t t0=clock();
  int attempt=0, solved=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    attempt++; nodes=0; seln=0; firstfree=0;
    for(int i=0;i<NC;i++) occ[i]=-1;
    if(dfs(NC)){ solved=1; break; }
  }
  printf("%dx%d pieces=%d solved=%d attempts=%d\n",W,H,NC/7,solved,attempt);
  if(solved){ FILE*f=fopen("/work/w/rect.txt","w"); for(int i=0;i<seln;i++){ for(int s=0;s<7;s++) fprintf(f,"%d %d ",pc[sel[i]][s]%W,pc[sel[i]][s]/W); fprintf(f,"\n"); } fclose(f); }
  return 0;
}
