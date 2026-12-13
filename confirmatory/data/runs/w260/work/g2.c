#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int id[7][8][9],adj[N][6];
static void build(void){int c=0;
 for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++)id[x][y][z]=c++;
 for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){int v=id[x][y][z],k=0;
  adj[v][k++]=id[(x+1)%7][y][z];adj[v][k++]=id[(x+6)%7][y][z];
  adj[v][k++]=id[x][(y+1)%8][z];adj[v][k++]=id[x][(y+7)%8][z];
  adj[v][k++]=id[x][y][(z+1)%9];adj[v][k++]=id[x][y][(z+8)%9];}}
static int c[N],used[N],P[1100],bp[N],bl=0;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int onward(int w){int o=0;for(int j=0;j<6;j++){int u=adj[w][j];if(!used[u]&&c[u]==0)o++;}return o;}
static int blk(int w){int o=0;for(int j=0;j<6;j++){int u=adj[w][j];if(c[u]>=2)o++;}return o;}
static int gen(int e,int*out,int mode){int cd[6],cc=0,bsc=1<<30;
 for(int k=0;k<6;k++){int u=adj[e][k];if(used[u]||c[u]!=1)continue;
  int o = mode==3?blk(u):(mode==2?-onward(u):onward(u));
  if(o<bsc){bsc=o;cc=0;cd[cc++]=u;}else if(o==bsc&&cc<6)cd[cc++]=u;}
 for(int i=0;i<cc;i++)out[i]=cd[i];return cc;}
static int grow(int lo,int hi,int mode){int ca[6],cb[6];
 while(1){int na=gen(P[hi],ca,mode),nb=gen(P[lo],cb,mode);
  if(!na&&!nb)break;int side;
  if(!na)side=1;else if(!nb)side=0;else side=rnd()&1;
  int*u=side?cb:ca,n=side?nb:na;int w=u[rnd()%n];
  if(side)P[--lo]=w;else P[++hi]=w;
  used[w]=1;for(int k=0;k<6;k++)c[adj[w][k]]++;}
 return hi-lo+1;}
static void save(void){FILE*f=fopen("/work/sol2.txt","w");
 for(int i=0;i<bl;i++){int v=bp[i],z=v%9,t=v/9,y=t%8,x=t/8;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
int main(int argc,char**argv){build();
 double secs=argc>1?atof(argv[1]):30;rs^=(unsigned long long)time(NULL)*2654435761ULL;
 clock_t t0=clock();long long it=0;
 memset(c,0,sizeof(c));memset(used,0,sizeof(used));
 int lo=550,hi=549;int s=rnd()%N;P[++hi]=s;used[s]=1;for(int k=0;k<6;k++)c[adj[s][k]]++;
 bl=grow(lo,hi,0);for(int i=0;i<bl;i++)bp[i]=P[lo+i];save();
 printf("init %d\n",bl);fflush(stdout);
 while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){it++;
  memset(c,0,sizeof(c));memset(used,0,sizeof(used));
  int p;
  if((rnd()%100)<12)p=0;else p=(int)(rnd()%(unsigned)(bl?bl:1));
  lo=550;hi=549;
  for(int i=0;i<p;i++){int v=bp[i];P[++hi]=v;used[v]=1;for(int k=0;k<6;k++)c[adj[v][k]]++;}
  if(p==0){int s2=rnd()%N;P[++hi]=s2;used[s2]=1;for(int k=0;k<6;k++)c[adj[s2][k]]++;}
  int m=(int)(rnd()%5);m=(m==4)?0:m;
  int len=grow(lo,hi,m);
  if(len>bl){bl=len;for(int i=0;i<bl;i++)bp[i]=P[lo+i];save();printf("best %d it %lld\n",bl,it);fflush(stdout);}
 }
 printf("final %d it %lld\n",bl,it);return 0;}
