#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64;
static unsigned int rs=12345u;
static inline unsigned int rnd(){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static int W,H,wx,wy;
static int nori=8;
static int ori[8][7][2];
static int baseP[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static void norm7(int c[7][2],int out[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}}
static void genOrients(){int cur[7][2],tmp[7][2],n[7][2],m[7][2];memcpy(cur,baseP,sizeof(cur));int k=0;
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}memcpy(cur,tmp,sizeof(cur));
  norm7(cur,n);int dup=0;for(int q=0;q<k;q++){int s=1;for(int i=0;i<7;i++)if(ori[q][i][0]!=n[i][0]||ori[q][i][1]!=n[i][1]){s=0;break;}if(s){dup=1;break;}}
  if(!dup){memcpy(ori[k],n,sizeof(n));k++;}
  for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}norm7(m,n);dup=0;
  for(int q=0;q<k;q++){int s=1;for(int i=0;i<7;i++)if(ori[q][i][0]!=n[i][0]||ori[q][i][1]!=n[i][1]){s=0;break;}if(s){dup=1;break;}}
  if(!dup){memcpy(ori[k],n,sizeof(n));k++;}}
 nori=k;}
#define MAXP 30000
static int pc[7]; static int pcell[MAXP][7]; static int np=0;
static int cstart[5000]; static int *clist;
static u64 occ[200]; static u64 dead[200];
static int stack[500],sn=0; static int bestIds[500],bestN=0;
static long nodes,nodeLimit;
static void dfs(int wantAll){
  if(++nodes>nodeLimit)return;
  int found=-1;
  for(int y=0;y<H;y++){u64 fr=(~occ[y])&(~dead[y])&((1ULL<<W)-1);if(fr){found=y*W+__builtin_ctzll(fr);break;}}
  if(found<0){ if(sn>bestN){bestN=sn;memcpy(bestIds,stack,sizeof(int)*sn);} return; }
  int c=found;int s=cstart[c],e=cstart[c+1];static int buf[200];int cnt=0;
  for(int i=s;i<e;i++){int id=clist[i];int ok=1;for(int k=0;k<7;k++)if(occ[pcell[id][k]/W]>>(pcell[id][k]%W)&1ULL){ok=0;break;}if(ok&&cnt<200)buf[cnt++]=id;}
  for(int i=cnt-1;i>0;i--){int j=rndi(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int i=0;i<cnt;i++){int id=buf[i];for(int k=0;k<7;k++)occ[pcell[id][k]/W]|=1ULL<<(pcell[id][k]%W);stack[sn++]=id;dfs(wantAll);sn--;for(int k=0;k<7;k++)occ[pcell[id][k]/W]&=~(1ULL<<(pcell[id][k]%W));if(nodes>nodeLimit)return;}
  if(!wantAll){int cy=found/W,cx=found%W;dead[cy]|=1ULL<<cx;dfs(wantAll);dead[cy]&=~(1ULL<<cx);}
}
int main(int argc,char**argv){ int wa=0;
  W=atoi(argv[1]);H=atoi(argv[2]);wx=atoi(argv[3]);wy=atoi(argv[4]);
  double tl=argc>5?atof(argv[5]):10.0; long nl=argc>6?atol(argv[6]):200000; if(argc>7)wa=atoi(argv[7]);
  genOrients();
  np=0;
  for(int o=0;o<nori;o++)for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
    int ok=1;for(int i=0;i<7;i++){int x=dx+ori[o][i][0],y=dy+ori[o][i][1];if(wx)x=((x%W)+W)%W;else if(x<0||x>=W){ok=0;break;}if(wy)y=((y%H)+H)%H;else if(y<0||y>=H){ok=0;break;}pcell[np][i]=y*W+x;}
    if(ok){int dup=0;for(int i=0;i<7&&!dup;i++)for(int j=i+1;j<7;j++)if(pcell[np][i]==pcell[np][j]){dup=1;break;}if(!dup)np++;}
  }
  int *cnt=calloc(W*H+1,sizeof(int));
  for(int i=0;i<np;i++)for(int k=0;k<7;k++)cnt[pcell[i][k]]++;
  cstart[0]=0;for(int i=0;i<W*H;i++)cstart[i+1]=cstart[i]+cnt[i];
  clist=malloc(sizeof(int)*cstart[W*H]);
  int*pos=malloc(sizeof(int)*W*H);memcpy(pos,cstart,sizeof(int)*W*H);
  for(int i=0;i<np;i++)for(int k=0;k<7;k++)clist[pos[pcell[i][k]]++]=i;
  clock_t t0=clock();
  int found=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    memset(occ,0,sizeof(occ));memset(dead,0,sizeof(dead));sn=0;bestN=0;nodes=0;nodeLimit=nl;
    dfs(wa);
    if(bestN*7==W*H){found=1;break;}
  }
  printf("W=%d H=%d wrap=%d,%d cells=%d np=%d tiled=%d best=%d (%.1fs)\n",W,H,wx,wy,W*H,np,found,bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(found){FILE*f=fopen("/work/w/rectsol.txt","w");for(int i=0;i<bestN;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",pcell[bestIds[i]][k]%W,pcell[bestIds[i]][k]/W);fprintf(f,"\n");}fclose(f);}
  return 0;
}
