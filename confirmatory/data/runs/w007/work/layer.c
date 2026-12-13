#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define LY 8
#define LX 7
#define LP 56
#define LZ 9
static int nbr2[LP][4];
static int blocked[LP];      /* >0 => forbidden in current layer */
static int inpath[LP], cnt[LP];
static int lay[LZ][LP];      /* path positions per layer */
static int laylen[LZ];
static int S;                /* target layer size */
static int curz, curlen;
static long long nodes, nodeLimit;
static double t0, tl;
static int found;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int p2(int x,int y){return x+LX*y;}
static void build(void){for(int y=0;y<LY;y++)for(int x=0;x<LX;x++){int v=p2(x,y),k=0;
  nbr2[v][k++]=p2((x+1)%LX,y); nbr2[v][k++]=p2((x+LX-1)%LX,y);
  nbr2[v][k++]=p2(x,(y+1)%LY); nbr2[v][k++]=p2(x,(y+LY-1)%LY);}}
static void emit(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int z=0;z<LZ;z++) for(int i=0;i<laylen[z];i++){int p=lay[z][i]; fprintf(f,"%d %d %d\n",p%LX,p/LX,z);} 
  fclose(f);
  found=1;
}
static int laydfs(void);
static int startlayer(int z,int entry){
  int added[LP],na=0;
  int scnt[LP], sinp[LP];
  memcpy(scnt,cnt,sizeof(cnt)); memcpy(sinp,inpath,sizeof(inpath));
  memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath));
  if(z==LZ-1){ for(int i=0;i<laylen[0];i++){int p=lay[0][i]; if(!blocked[p]){added[na++]=p; blocked[p]++;}} }
  if(blocked[entry]){ for(int i=0;i<na;i++) blocked[added[i]]--; return 0; }
  curz=z; curlen=1; lay[z][0]=entry; inpath[entry]=1;
  for(int k=0;k<4;k++){int w=nbr2[entry][k]; if(!inpath[w]) cnt[w]++;}
  int r=laydfs();
  for(int k=0;k<4;k++){int w=nbr2[entry][k]; if(!inpath[w]) cnt[w]--;}
  inpath[entry]=0;
  for(int i=0;i<na;i++) blocked[added[i]]--;
  memcpy(cnt,scnt,sizeof(cnt)); memcpy(inpath,sinp,sizeof(inpath));
  return r;
}
static int laydfs(void){
  if(found) return 1;
  if(nodes++>nodeLimit) return 1;
  if((nodes&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl){nodeLimit=-1;return 1;}
  if(curlen==S){
    laylen[curz]=S;
    if(curz==LZ-1){ emit(); return 1; }
    int exit=lay[curz][S-1];
    /* forbid layer curz set except exit */
    int added[LP],na=0;
    for(int i=0;i<S-1;i++){int p=lay[curz][i]; if(blocked[p]==0){added[na++]=p;} blocked[p]++;}
    int r=0;
    if(!blocked[exit]){
      int savez=curz, savelen=curlen;
      r=startlayer(curz+1,exit);
      curz=savez; curlen=savelen;
    }
    for(int i=0;i<na;i++) blocked[added[i]]--;
    return r;
  }
  int u=lay[curz][curlen-1];
  int cand[4],sc[4],nc=0;
  for(int k=0;k<4;k++){int w=nbr2[u][k];
    if(blocked[w]||inpath[w]||cnt[w]!=1) continue;
    int s=0; for(int j=0;j<4;j++){int z=nbr2[w][j]; if(!blocked[z]&&!inpath[z]&&cnt[z]==0)s++;}
    cand[nc]=w;sc[nc]=s;nc++;}
  if(!nc) return 0;
  for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1;
    while(j>=0&&(sc[j]>s||(sc[j]==s&&(rnd()&1)))){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}
    cand[j+1]=c;sc[j+1]=s;}
  for(int i=0;i<nc;i++){int w=cand[i];
    lay[curz][curlen++]=w; inpath[w]=1;
    for(int k=0;k<4;k++){int z=nbr2[w][k]; if(!inpath[z]) cnt[z]++;}
    int r=laydfs();
    curlen--; inpath[w]=0;
    for(int k=0;k<4;k++){int z=nbr2[w][k]; if(!inpath[z]) cnt[z]--;}
    if(r) return 1;}
  return 0;
}
int main(int argc,char**argv){
  S=argc>1?atoi(argv[1]):28; tl=argc>2?atof(argv[2]):10; nodeLimit=argc>3?atoll(argv[3]):200000000LL;
  if(argc>4) rs=atoll(argv[4])*2654435761ULL+77ULL;
  build(); t0=clock(); found=0;
  int rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl && !found){
    memset(blocked,0,sizeof(blocked)); memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
    nodes=0;
    int st=(int)(rnd()%LP);
    startlayer(0,st);
    rounds++;
    /* reset all */
    memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
  }
  if(found) printf("FOUND S=%d rounds=%d\n",S,rounds); else printf("none S=%d rounds=%d\n",S,rounds);
  return 0;
}
