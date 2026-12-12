#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int nx=7,ny=8,nz=9;
static int id[7][8][9];
static int adj[N][6];
static void build(void){int c=0;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++)id[x][y][z]=c++;
 for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){int v=id[x][y][z],k=0;
  adj[v][k++]=id[(x+1)%nx][y][z];adj[v][k++]=id[(x+nx-1)%nx][y][z];
  adj[v][k++]=id[x][(y+1)%ny][z];adj[v][k++]=id[x][(y+ny-1)%ny][z];
  adj[v][k++]=id[x][y][(z+1)%nz];adj[v][k++]=id[x][y][(z+nz-1)%nz];}}
static int c[N],used[N],P[1100],best[N],bestlen=0;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void save(const char*fn,int*p,int lo,int hi){FILE*f=fopen(fn,"w");
 for(int i=lo;i<=hi;i++){int v=p[i],z=v%nz,t=v/nz,y=t%ny,x=t/ny;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
static int onward(int w){int o=0;for(int j=0;j<6;j++){int u=adj[w][j];if(!used[u]&&c[u]==0)o++;}return o;}
static int cands(int e,int*out,int warn){int n=0,bsc=1<<30,cc=0,cd[6];
 for(int k=0;k<6;k++){int u=adj[e][k];if(used[u]||c[u]!=1)continue;
  if(warn){int o=onward(u);if(o<bsc){bsc=o;cc=0;cd[cc++]=u;}else if(o==bsc)cd[cc++]=u;}
  else cd[cc++]=u;}
 if(warn){for(int i=0;i<cc;i++)out[n++]=cd[i];}else{for(int i=0;i<cc;i++)out[n++]=cd[i];}
 return n;}
static int bidi(int start,int warn){
 memset(c,0,sizeof(c));memset(used,0,sizeof(used));
 int lo=550,hi=549;P[++hi]=start;used[start]=1;for(int k=0;k<6;k++)c[adj[start][k]]++;
 int ca[6],cb[6];
 while(1){
  int na=cands(P[hi],ca,warn),nb=cands(P[lo],cb,warn);
  if(na==0&&nb==0)break;
  int side; if(na==0)side=1;else if(nb==0)side=0;else side=(rnd()&1);
  int*w=side?cb:ca, n=side?nb:na;
  int u=w[rnd()%n];
  if(side){P[--lo]=u;}else{P[++hi]=u;}
  used[u]=1;for(int k=0;k<6;k++)c[adj[u][k]]++;
 }
 return hi-lo+1;}
int main(int argc,char**argv){
 build();double secs=argc>1?atof(argv[1]):10;int warn=argc>2?atoi(argv[2]):1;
 rs^=(unsigned long long)time(NULL)*2654435761ULL;clock_t t0=clock();long long tries=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
  int s=rnd()%N;int len=bidi(s,warn);tries++;
  if(len>bestlen){bestlen=len;memcpy(best,P+550-sizeof(best)/4*0,sizeof(int)*0);save("/work/best2.txt",P,550+549-len+1,549);
   /* recompute lo: hi=549, len -> lo=550-len */
   save("/work/best2.txt",P,550-len,549);printf("best %d tries %lld\n",bestlen,tries);fflush(stdout);}
 }
 printf("final %d tries %lld\n",bestlen,tries);return 0;}
