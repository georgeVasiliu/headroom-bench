#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
static inline int idx(int x,int y,int z){return x+7*y+56*z;}
void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}
unsigned char inpath[N];
int path[N]; int plen;
static inline int degp(int c){int d=0;for(int i=0;i<6;i++) d+=inpath[nb[c][i]];return d;}
int best=0,bestpath[N];
int callbest=0,callpath[N];
long long nodes,nodelimit;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void save(void){
  FILE*f=fopen("best_lns.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
void dfs(void){
  if(plen>callbest){callbest=plen;memcpy(callpath,path,plen*4);}
  if(plen>best){best=plen;memcpy(bestpath,path,best*4);save();printf("best %d\n",best);fflush(stdout);}
  if(nodes++>nodelimit)return;
  int a=path[0],b=path[plen-1];
  int ca[6],na=0,cb[6],nbb=0;
  for(int i=0;i<6;i++){int c=nb[a][i];if(!inpath[c]&&degp(c)==1)ca[na++]=c;}
  if(plen>1)for(int i=0;i<6;i++){int c=nb[b][i];if(!inpath[c]&&degp(c)==1)cb[nbb++]=c;}
  if(!na&&!nbb)return;
  int first=(nbb<na);
  for(int e=0;e<2;e++){
    int end=(e==0)?first:1-first;int*cc=end?cb:ca;int n=end?nbb:na;
    if(!n)continue;
    for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=cc[i];cc[i]=cc[j];cc[j]=t;}
    for(int i=0;i<n;i++){int c=cc[i];inpath[c]=1;
      if(end){path[plen++]=c;dfs();plen--;}else{memmove(path+1,path,plen*4);path[0]=c;plen++;dfs();plen--;memmove(path,path+1,plen*4);}
      inpath[c]=0;if(nodes>nodelimit)return;}
  }
}
int curlen=0,curpath[N];
int main(int argc,char**argv){
  double tlim=atof(argv[1]); nodelimit=atoll(argv[2]); int seed=atoi(argv[3]);
  rs=88172645463325252ULL+seed*7919ULL;
  build(); clock_t t0=clock();
  { FILE*f=fopen("best_lns.txt","r");
    if(f){ int x,y,z,n=0; while(fscanf(f,"%d %d %d",&x,&y,&z)==3) bestpath[n++]=idx(x,y,z); fclose(f);
      if(n>best){best=n;memcpy(curpath,bestpath,n*4);curlen=n;} } }
  /* init */
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim*0.15){
    memset(inpath,0,sizeof inpath);plen=1;path[0]=rnd(N);inpath[path[0]]=1;nodes=0;
    nodelimit=2000; dfs();
  }
  memcpy(curpath,bestpath,best*4);curlen=best;
  long long it=0; int acc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    it++;
    /* choose keep-prefix length */
    int keep;
    if(rnd(100)<80) keep = curlen/2 + rnd(curlen/2);
    else keep = 1+rnd(curlen);
    int fromback = rnd(2);
    memset(inpath,0,sizeof inpath);
    if(fromback){ memcpy(path,curpath,keep*4); plen=keep; }
    else { for(int i=0;i<keep;i++) path[i]=curpath[curlen-keep+i]; plen=keep; }
    for(int i=0;i<plen;i++) inpath[path[i]]=1;
    nodes=0; nodelimit=300+rnd(2500);
    callbest=plen; memcpy(callpath,path,plen*4);
    dfs();
    int nl=callbest;
    if(nl>curlen || (nl==curlen&&rnd(100)<50) || (nl>=curlen-3&&rnd(100)<5)){
      memcpy(curpath,callpath,nl*4); curlen=nl; acc++;
    }
    if(rnd(1000)<2){ /* full restart from greedy */
      memset(inpath,0,sizeof inpath);plen=1;path[0]=rnd(N);inpath[path[0]]=1;nodes=0;nodelimit=3000;
      callbest=plen;memcpy(callpath,path,4);dfs();
      if(callbest>curlen){memcpy(curpath,callpath,callbest*4);curlen=callbest;acc++;}
    }
  }
  printf("final %d iters %lld acc %d\n",best,it,acc);
  return 0;
}
