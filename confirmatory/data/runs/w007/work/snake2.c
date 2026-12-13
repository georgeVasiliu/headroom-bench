#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
#define DX 7
#define DY 8
#define DZ 9
static int nbr[N][6],cnt[N],path[N],best,bestpath[N];
static char inpath[N];
static int plen; static long long nodes,nodeLimit; static double t0,timeLimit; static int mode;
static inline int idx(int x,int y,int z){return x+DX*(y+DY*z);}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void save(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%DX,(v/DX)%DY,v/(DX*DY));}fclose(f);}
static void build(void){for(int z=0;z<DZ;z++)for(int y=0;y<DY;y++)for(int x=0;x<DX;x++){int v=idx(x,y,z),k=0;
nbr[v][k++]=idx((x+1)%DX,y,z);nbr[v][k++]=idx((x+DX-1)%DX,y,z);nbr[v][k++]=idx(x,(y+1)%DY,z);nbr[v][k++]=idx(x,(y+DY-1)%DY,z);nbr[v][k++]=idx(x,y,(z+1)%DZ);nbr[v][k++]=idx(x,y,(z+DZ-1)%DZ);}}
static int dfs(void){
  if(nodes++>nodeLimit)return 1;
  if(plen>best){best=plen;memcpy(bestpath,path,sizeof(int)*plen);save();}
  if((nodes&1023)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>timeLimit){nodeLimit=-1;return 1;}
  int u=path[plen-1],cand[6],sc[6],nc=0;
  for(int k=0;k<6;k++){int w=nbr[u][k];if(inpath[w]||cnt[w]!=1)continue;
    int s=0;for(int j=0;j<6;j++){int z=nbr[w][j];if(!inpath[z]&&cnt[z]==0)s++;}
    cand[nc]=w;sc[nc]=s;nc++;}
  if(!nc)return 0;
  for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1;
    while(j>=0&&(sc[j]>s||(sc[j]==s&&(rnd()&1)))){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}
    cand[j+1]=c;sc[j+1]=s;}
  if(mode==3){for(int i=0;i<nc/2;i++){int t=cand[i];cand[i]=cand[nc-1-i];cand[nc-1-i]=t;}}
  for(int i=0;i<nc;i++){
    if(mode==2&&nc>1){int j=i+(int)(rnd()%(nc-i));int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    if(mode==4&&nc>1&&(rnd()%100)<35){int j=i+(int)(rnd()%(nc-i));int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    int w=cand[i];
    inpath[w]=1;path[plen++]=w;
    for(int j=0;j<6;j++){int z=nbr[w][j];if(!inpath[z])cnt[z]++;}
    int ab=dfs();
    plen--;inpath[w]=0;
    for(int j=0;j<6;j++){int z=nbr[w][j];if(!inpath[z])cnt[z]--;}
    if(ab)return 1;
  }
  return 0;
}
static void reset(int start){memset(cnt,0,sizeof(cnt));memset(inpath,0,sizeof(inpath));plen=0;inpath[start]=1;path[plen++]=start;for(int j=0;j<6;j++)cnt[nbr[start][j]]++;}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10;long long nl=argc>2?atoll(argv[2]):100000000LL;
  mode=argc>3?atoi(argv[3]):1; if(argc>4)rs=(unsigned long long)atoll(argv[4])*2654435761ULL+12345ULL;
  build();t0=clock();timeLimit=tl;best=0;
  FILE*f=fopen("/work/best.txt","r");
  if(f){int x,y,z;while(fscanf(f,"%d %d %d",&x,&y,&z)==3&&best<N)bestpath[best++]=idx(x,y,z);fclose(f);}
  int rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    if(best>=4&&(rnd()%3)!=0){
      int k=(int)(rnd()%best);reset(bestpath[0]);int ok=1;
      for(int i=1;i<=k;i++){int w=bestpath[i];if(inpath[w]||cnt[w]!=1){ok=0;break;}inpath[w]=1;path[plen++]=w;for(int j=0;j<6;j++){int z=nbr[w][j];if(!inpath[z])cnt[z]++;}}
      if(!ok)continue;
    } else reset((int)(rnd()%N));
    nodes=0;nodeLimit=nl;dfs();rounds++;
  }
  save();printf("mode=%d best=%d rounds=%d\n",mode,best,rounds);return 0;
}
