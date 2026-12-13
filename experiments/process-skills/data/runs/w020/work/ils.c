#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
static inline int idx(int x,int y,int z){return x+7*y+56*z;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}
unsigned char inpath[N];
int path[2*N]; int head,tail; /* path[head..tail] */
static inline int deg_in_path(int c){int d=0;for(int i=0;i<6;i++) if(inpath[nb[c][i]]) d++;return d;}
static inline int count_cands(int v){int n=0;for(int i=0;i<6;i++){int c=nb[v][i]; if(!inpath[c]&&deg_in_path(c)==1)n++;}return n;}
int cands[6],nc;
static inline int grow_end(int end){ /* end 0 = front,1=back; returns 1 if extended */
  int v = end? path[tail] : path[head];
  nc=0;
  for(int i=0;i<6;i++){int c=nb[v][i]; if(!inpath[c]&&deg_in_path(c)==1) cands[nc++]=c;}
  if(!nc) return 0;
  int pick;
  if(nc==1) pick=0;
  else {
    /* prefer candidate with fewest future options sometimes, else random */
    if(rnd(100)<60){
      int bestv=-1,bo=99;
      for(int i=0;i<nc;i++){int o=count_cands(cands[i]); if(o<bo||(o==bo&&rnd(2))){bo=o;bestv=i;}}
      pick=bestv;
    } else pick=rnd(nc);
  }
  int c=cands[pick]; inpath[c]=1;
  if(end) path[++tail]=c; else path[--head]=c;
  return 1;
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):30.0;
  if(argc>2) rngstate=(unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  build();
  clock_t t0=clock();
  int best=0; int bestpath[N];
  /* init: random greedy */
  while(1){
    memset(inpath,0,sizeof inpath);
    head=tail=N; int s=rnd(N); path[head]=s; inpath[s]=1;
    for(;;){
      int a=grow_end(0), b=grow_end(1);
      if(!a&&!b) break;
    }
    int len=tail-head+1;
    if(len>best){best=len;memcpy(bestpath,path+head,len*sizeof(int));}
    break;
  }
  printf("init %d\n",best);
  int curlen=best; int curpath[N]; memcpy(curpath,bestpath,best*sizeof(int));
  long long iters=0, acc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    iters++;
    /* load current path */
    memset(inpath,0,sizeof inpath);
    head=tail=N; memcpy(path+head,curpath,curlen*sizeof(int));
    for(int i=0;i<curlen;i++) inpath[curpath[i]]=1;
    /* ruin: remove r from a random end */
    int r = 1+rnd(curlen>60?60:curlen-1);
    int end=rnd(2);
    for(int i=0;i<r;i++){ if(end){inpath[path[tail]]=0;tail--;} else {inpath[path[head]]=0;head++;} }
    /* recreate with randomized greedy */
    for(;;){ int a=grow_end(0), b=grow_end(1); if(!a&&!b)break; }
    int len=tail-head+1;
    if(len>=curlen || (rnd(1000)<5)){
      if(len>=curlen){ memcpy(curpath,path+head,len*sizeof(int)); curlen=len; acc++; }
    }
    if(len>best){best=len; memcpy(bestpath,path+head,len*sizeof(int));
      printf("best %d iters %lld\n",best,iters); fflush(stdout);
      FILE*f=fopen("best_ils.txt","w");
      for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
      fclose(f);
    }
  }
  printf("final %d iters %lld acc %lld\n",best,iters,acc);
  return 0;
}
