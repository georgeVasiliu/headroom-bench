#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXP 40000
#define MAXC 4096
static int W,H,NH,NC;
typedef struct{int c[7];}Pl;
static Pl pl[MAXP]; static int npl;
static int listStart[MAXC+1], *listData; static int nlist;
static int cnt[MAXP];
static int avail[MAXC];
static char occ[MAXC];
static int placed[MAXP]; static int nplaced;
static int best=-1;
static clock_t tstart; static double tlimit;
static long long nodes;
static unsigned long long rs;
static unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static int shp[8][7][2]; static int nsh;
static int MRV;
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nplaced;i++){int p=placed[i];for(int k=0;k<7;k++){int c=pl[p].c[k];fprintf(f,"%d %d ",c%W,c/W);}fprintf(f,"\n");}
  fclose(f);
}
static void cover(int p){
  for(int k=0;k<7;k++){int c=pl[p].c[k];occ[c]=1;
    for(int i=listStart[c];i<listStart[c+1];i++){int q=listData[i];if(++cnt[q]==1){for(int j=0;j<7;j++)avail[pl[q].c[j]]--;}}}
}
static void uncover(int p){
  for(int k=0;k<7;k++){int c=pl[p].c[k];occ[c]=0;
    for(int i=listStart[c];i<listStart[c+1];i++){int q=listData[i];if(--cnt[q]==0){for(int j=0;j<7;j++)avail[pl[q].c[j]]++;}}}
}
static void covercell(int c){
  occ[c]=1;
  for(int i=listStart[c];i<listStart[c+1];i++){int q=listData[i];if(++cnt[q]==1){for(int j=0;j<7;j++)avail[pl[q].c[j]]--;}}
}
static void uncovecell(int c){
  occ[c]=0;
  for(int i=listStart[c];i<listStart[c+1];i++){int q=listData[i];if(--cnt[q]==0){for(int j=0;j<7;j++)avail[pl[q].c[j]]++;}}
}
static int search(int holesLeft){
  nodes++;
  if((nodes&1023)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>tlimit) return -2;
  int freecnt=0,bestv=1<<30,pick=-1;
  if(MRV){
    for(int c=0;c<NC;c++) if(!occ[c]){freecnt++; if(avail[c]<bestv)bestv=avail[c];}
    if(!freecnt){ if(nplaced>best){best=nplaced; save("best.txt"); fprintf(stderr,"best %d\n",best);} return 1; }
    int ncand=0;
    for(int c=0;c<NC;c++) if(!occ[c]&&avail[c]==bestv){ncand++; if(rnd()%(unsigned)ncand==0)pick=c;}
  } else {
    for(int c=0;c<NC;c++) if(!occ[c]){freecnt++; if(pick<0)pick=c;}
    if(!freecnt){ if(nplaced>best){best=nplaced; save("best.txt"); fprintf(stderr,"best %d\n",best);} return 1; }
  }
  if(freecnt%7 > holesLeft) return 0;
  int r;
  int cands[256],ncd=0;
  for(int i=listStart[pick];i<listStart[pick+1];i++){int q=listData[i];if(cnt[q]==0&&ncd<256)cands[ncd++]=q;}
  if(ncd==0 && holesLeft==0) return 0;
  for(int i=ncd-1;i>0;i--){int j=rnd()%(unsigned)(i+1);int t=cands[i];cands[i]=cands[j];cands[j]=t;}
  for(int i=0;i<ncd;i++){
    int q=cands[i]; cover(q); placed[nplaced++]=q;
    r=search(holesLeft);
    nplaced--; uncover(q);
    if(r!=0) return r;
  }
  if(holesLeft>0){ covercell(pick); r=search(holesLeft-1); uncovecell(pick); if(r!=0)return r; }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);NH=atoi(argv[3]);tlimit=atof(argv[4]);rs=strtoull(argv[5],0,10);MRV=atoi(argv[6]);
  NC=W*H;
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  nsh=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];if(m)a=-a;t[i][0]=a;t[i][1]=b;}
      int mnx=99,mny=99;for(int i=0;i<7;i++){if(t[i][0]<mnx)mnx=t[i][0];if(t[i][1]<mny)mny=t[i][1];}
      int dup=0;
      for(int j=0;j<nsh;j++){int eq=1;for(int i=0;i<7;i++){int a=t[i][0]-mnx,b=t[i][1]-mny;int f=0;for(int k=0;k<7;k++)if(shp[j][k][0]==a&&shp[j][k][1]==b){f=1;break;}if(!f){eq=0;break;}}if(eq){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0]-mnx;shp[nsh][i][1]=t[i][1]-mny;}nsh++;}
    }
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][1];n2[i][1]=-cur[i][0];}
    memcpy(cur,n2,sizeof(n2));
  }
  npl=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    for(int y=0;y+my<H;y++)for(int x=0;x+mx<W;x++){
      for(int i=0;i<7;i++)pl[npl].c[i]=(y+shp[s][i][1])*W+(x+shp[s][i][0]);
      npl++;
    }
  }
  listData=malloc(sizeof(int)*7*npl+16);
  for(int c=0;c<=NC;c++)listStart[c]=0;
  for(int p=0;p<npl;p++)for(int k=0;k<7;k++)listStart[pl[p].c[k]+1]++;
  for(int c=0;c<NC;c++)listStart[c+1]+=listStart[c];
  {int*pos=malloc(sizeof(int)*(NC+1));memcpy(pos,listStart,sizeof(int)*(NC+1));
   for(int p=0;p<npl;p++)for(int k=0;k<7;k++)listData[pos[pl[p].c[k]]++]=p;
   free(pos);}
  for(int c=0;c<NC;c++)avail[c]=listStart[c+1]-listStart[c];
  memset(cnt,0,sizeof(int)*npl);
  memset(occ,0,sizeof(char)*NC);
  tstart=clock();
  int r=search(NH);
  fprintf(stderr,"done r=%d best=%d nodes=%lld\n",r,best,nodes);
  printf("%d\n",best);
  return 0;
}
