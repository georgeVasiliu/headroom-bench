#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define XD 7
#define YD 8
#define ZD 9
#define N (XD*YD*ZD)
static int nbr[N][6];
static const char*outfn="o.txt";
static int pos[N],cnt[N];
static int P[N],m;
static uint64_t rs;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int vid(int x,int y,int z){return (x*YD+y)*ZD+z;}
static void build(){for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){int v=vid(x,y,z),k=0;
 nbr[v][k++]=vid((x+1)%XD,y,z);nbr[v][k++]=vid((x+XD-1)%XD,y,z);nbr[v][k++]=vid(x,(y+1)%YD,z);nbr[v][k++]=vid(x,(y+YD-1)%YD,z);nbr[v][k++]=vid(x,y,(z+1)%ZD);nbr[v][k++]=vid(x,y,(z+ZD-1)%ZD);}}
static void clear(){for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}m=0;}
static void add(int v){pos[v]=m;P[m++]=v;for(int j=0;j<6;j++)cnt[nbr[v][j]]++;}
static void rem(){int v=P[--m];pos[v]=-1;for(int j=0;j<6;j++)cnt[nbr[v][j]]--;}
static void rev(){for(int i=0;i<m/2;i++){int a=P[i],b=P[m-1-i];P[i]=b;P[m-1-i]=a;pos[a]=m-1-i;pos[b]=i;}}
static int bestlen=0,bestbuf[N];
static void saveres(){if(m>bestlen){bestlen=m;memcpy(bestbuf,P,m*sizeof(int));
 FILE*f=fopen(outfn,"w");for(int i=0;i<m;i++){int v=P[i];fprintf(f,"%d %d %d\n",v/(YD*ZD),(v/ZD)%YD,v%ZD);}fclose(f);}}
static int ext(){
  int v=P[m-1];int cand[6],sc[6],nc=0;
  for(int j=0;j<6;j++){int u=nbr[v][j];if(pos[u]>=0||cnt[u]>1)continue;
    int s=0;for(int k=0;k<6;k++){int w=nbr[u][k];if(pos[w]<0&&cnt[w]==0)s++;}
    cand[nc]=u;sc[nc]=s;nc++;}
  if(!nc)return 0;
  int mn=99;for(int i=0;i<nc;i++)if(sc[i]<mn)mn=sc[i];
  int pk[6],np=0;for(int i=0;i<nc;i++)if(sc[i]==mn)pk[np++]=i;
  add(cand[pk[rnd()%np]]);return 1;
}
static long nodes;
static int dbfound, dbbuf[N];
static void dfs(){
  if(nodes--<=0)return;
  if(m>dbfound){dbfound=m;memcpy(dbbuf,P,m*sizeof(int));}
  int v=P[m-1];int cand[6],sc[6],nc=0;
  for(int j=0;j<6;j++){int u=nbr[v][j];if(pos[u]>=0||cnt[u]>1)continue;
    int s=0;for(int k=0;k<6;k++){int w=nbr[u][k];if(pos[w]<0&&cnt[w]==0)s++;}
    cand[nc]=u;sc[nc]=s;nc++;}
  if(!nc)return;
  for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1;
    while(j>=0&&(sc[j]>s||(sc[j]==s&&(rnd()&1)))){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}
    cand[j+1]=c;sc[j+1]=s;}
  for(int i=0;i<nc;i++){add(cand[i]);dfs();rem();}
}
static void setpath(int*v,int len){clear();for(int i=0;i<len;i++)add(v[i]);}
static const char*outfn;
int main(int argc,char**argv){
  double tl=atof(argv[1]); long budget=atol(argv[2]); int K1=atoi(argv[3]); int K2=atoi(argv[4]);
  outfn=argc>6?argv[6]:"best_l2.txt";
  rs=argc>5?strtoull(argv[5],0,10):88172645463325252ULL;
  build();clear();
  int gb[N],gl=0;
  for(long r=0;r<100000;r++){clear();add(rnd()%N);int ok=1;while(ok){ok=0;if(ext())ok=1;}
    if(m>gl){gl=m;memcpy(gb,P,m*sizeof(int));}}
  setpath(gb,gl);saveres();
  clock_t t0=clock();long it=0,impr=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    int side=rnd()&1; if(side)rev();
    long kk=rnd()%100; int k;
    if(kk<50)k=1+(int)(rnd()%K1); else if(kk<85)k=1+(int)(rnd()%K2); else k=K2+(int)(rnd()%K2);
    if(k>=m)k=m-1; if(k<1){if(side)rev();continue;}
    int cut[N];for(int i=0;i<k;i++)cut[i]=P[m-1-i];
    for(int i=0;i<k;i++)rem();
    int curm=m;
    dbfound=m;memcpy(dbbuf,P,m*sizeof(int));
    nodes=budget;
    dfs();
    if(dbfound>curm){setpath(dbbuf,dbfound);impr++;saveres();}
    else if(dbfound==curm&&(rnd()%100)<40){setpath(dbbuf,dbfound);}
    else {for(int i=k-1;i>=0;i--)add(cut[i]);}
    if(side)rev();
  }
  printf("it %ld impr %ld best %d\n",it,impr,bestlen);
  return 0;
}
