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
int path[2*N]; int head,tail;
static inline int deg_in_path(int c){int d=0;for(int i=0;i<6;i++) d+=inpath[nb[c][i]];return d;}
static inline int count_cands(int v){int n=0;for(int i=0;i<6;i++){int c=nb[v][i]; if(!inpath[c]&&deg_in_path(c)==1)n++;}return n;}
int cands[6],nc;
int POL; /* 0=random,1=fewest,2=most */
static inline int grow_end(int end){
  int v = end? path[tail] : path[head];
  nc=0;
  for(int i=0;i<6;i++){int c=nb[v][i]; if(!inpath[c]&&deg_in_path(c)==1) cands[nc++]=c;}
  if(!nc) return 0;
  int pick=0;
  if(nc>1){
    if(POL==0) pick=(int)(rand()%nc);
    else {
      int bv=-1,bo= POL==1? 99:-1;
      for(int i=0;i<nc;i++){int o=count_cands(cands[i]); if(POL==1? (o<bo):(o>bo)){bo=o;bv=i;}}
      /* random tie-break */
      int cnt=0,idx2[6];
      for(int i=0;i<nc;i++){int o=count_cands(cands[i]); if(o==bo) idx2[cnt++]=i;}
      pick=idx2[rand()%cnt];
    }
  }
  int c=cands[pick]; inpath[c]=1;
  if(end) path[++tail]=c; else path[--head]=c;
  return 1;
}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
int best=0; int bestpath[N];
void save(void){
  FILE*f=fopen("best_ils2.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0; POL=argc>2?atoi(argv[2]):1;
  int maxr=argc>3?atoi(argv[3]):20; int rmode=argc>4?atoi(argv[4]):0;
  if(argc>5) rs=atoll(argv[5])*2654435761ULL+7;
  build(); clock_t t0=clock();
  /* initial: greedy restart */
  int curpath[N],curlen=0;
  long long it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim*0.3){
    memset(inpath,0,sizeof inpath); head=tail=N; int s=rnd(N); path[head]=s; inpath[s]=1;
    for(;;){int a=grow_end(0),b=grow_end(1); if(!a&&!b)break;}
    int len=tail-head+1; it++;
    if(len>curlen){curlen=len;memcpy(curpath,path+head,len*4);}
  }
  if(curlen>best){best=curlen;memcpy(bestpath,curpath,best*4);save();printf("init best %d\n",best);}
  /* ILS */
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    it++;
    memset(inpath,0,sizeof inpath); head=tail=N; memcpy(path+head,curpath,curlen*4);
    for(int i=0;i<curlen;i++) inpath[curpath[i]]=1;
    int r;
    if(rmode==0) r=1+rnd(maxr);
    else { r=1; while(r<maxr&&(rnd(3)==0)) r++; }
    if(r>=curlen) r=curlen-1;
    int end=rnd(2);
    for(int i=0;i<r;i++){ if(end){inpath[path[tail]]=0;tail--;} else {inpath[path[head]]=0;head++;} }
    /* grow from ruined end first, then other */
    for(;;){ int a=grow_end(end), b=grow_end(1-end); if(!a&&!b)break; }
    int len=tail-head+1;
    if(len>=curlen){ memcpy(curpath,path+head,len*4); curlen=len;
      if(len>best){best=len;memcpy(bestpath,curpath,best*4);save();printf("best %d it %lld t %.1f\n",best,it,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);} }
  }
  printf("final %d pol %d maxr %d rmode %d iters %lld\n",best,POL,maxr,rmode,it);
  return 0;
}
