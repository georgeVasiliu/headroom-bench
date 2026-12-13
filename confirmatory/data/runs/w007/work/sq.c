#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int A,B,N;
int nbr[400][4],cnt[400],path[400],best,bestpath[400];
char inpath[400];
int plen; long long nodes,nodeLimit; double t0,tl;
unsigned long long rs=1234567;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int idx(int x,int y){return x+A*y;}
static int dfs(void){
  if(nodes++>nodeLimit)return 1;
  if(plen>best){best=plen;memcpy(bestpath,path,sizeof(int)*plen);
     if(best==N-(N+2)/3) {printf("reached bound %d\n",best); return 1;} }
  if((nodes&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tl){nodeLimit=-1;return 1;}
  int u=path[plen-1],cand[4],sc[4],nc=0;
  for(int k=0;k<4;k++){int w=nbr[u][k];if(inpath[w]||cnt[w]!=1)continue;
    int s=0;for(int j=0;j<4;j++){int z=nbr[w][j];if(!inpath[z]&&cnt[z]==0)s++;}
    cand[nc]=w;sc[nc]=s;nc++;}
  if(!nc)return 0;
  for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1;
    while(j>=0&&(sc[j]>s||(sc[j]==s&&(rnd()&1)))){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}
    cand[j+1]=c;sc[j+1]=s;}
  for(int i=0;i<nc;i++){int w=cand[i];
    inpath[w]=1;path[plen++]=w;
    for(int j=0;j<4;j++){int z=nbr[w][j];if(!inpath[z])cnt[z]++;}
    int ab=dfs();plen--;inpath[w]=0;
    for(int j=0;j<4;j++){int z=nbr[w][j];if(!inpath[z])cnt[z]--;}
    if(ab)return 1;}
  return 0;
}
int main(int argc,char**argv){
  A=atoi(argv[1]);B=atoi(argv[2]);tl=atof(argv[3]);nodeLimit=atoll(argv[4]);
  N=A*B;
  for(int y=0;y<B;y++)for(int x=0;x<A;x++){int v=idx(x,y),k=0;
    nbr[v][k++]=idx((x+1)%A,y);nbr[v][k++]=idx((x+A-1)%A,y);
    nbr[v][k++]=idx(x,(y+1)%B);nbr[v][k++]=idx(x,(y+B-1)%B);}
  t0=clock();best=0;
  for(int s=0;s<N;s++){memset(cnt,0,sizeof(cnt));memset(inpath,0,sizeof(inpath));plen=0;
    inpath[s]=1;path[plen++]=s;for(int j=0;j<4;j++)cnt[nbr[s][j]]++;
    nodes=0; dfs();
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;}
  printf("%dx%d best=%d  bound=%d\n",A,B,best,(2*N-1)/3);
  for(int i=0;i<best;i++)printf("%d %d\n",bestpath[i]%A,bestpath[i]/A);
  return 0;
}
