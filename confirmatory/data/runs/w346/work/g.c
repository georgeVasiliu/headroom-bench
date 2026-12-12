#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
int pos[N], cnt[N], p[N], bp[N];
int bestlen=0;
double tlim;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void build_graph(){
  int dims[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z; int k=0; int c[3]={x,y,z};
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+dims[d])%dims[d];
      nb[v][k++]=(w[0]*8+w[1])*9+w[2];
    }
  }
}
void setprefix(int L){
  memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt));
  for(int i=0;i<L;i++){pos[p[i]]=i; for(int j=0;j<6;j++){int w=nb[p[i]][j]; if(pos[w]==-1) cnt[w]++;}}
}
int extend_rand(int L, int mode){
  while(1){
    int c=p[L-1]; int cand[6]; int nc=0;
    for(int j=0;j<6;j++){int u=nb[c][j]; if(pos[u]==-1 && cnt[u]==1) cand[nc++]=u;}
    if(!nc) break;
    int pick;
    if(mode==0) pick=cand[rand()%nc];
    else {
      int bestdeg=99,bi=0,ties=0;
      for(int t=0;t<nc;t++){
        int u=cand[t], d=0;
        for(int j=0;j<6;j++){int w=nb[u][j]; if(pos[w]==-1 && cnt[w]==0) d++;}
        if(d<bestdeg){bestdeg=d;bi=t;ties=1;} else if(d==bestdeg){ties++; if(rand()%ties==0) bi=t;}
      }
      pick=cand[bi];
    }
    int u=pick; pos[u]=L; p[L++]=u;
    for(int j=0;j<6;j++){int w=nb[u][j]; if(pos[w]==-1) cnt[w]++;}
  }
  return L;
}
int main(int argc,char**argv){
  double sec = argc>1?atof(argv[1]):10.0;
  int mode = argc>2?atoi(argv[2]):1;
  srand(argc>3?atoi(argv[3]):12345);
  build_graph();
  tlim=now()+sec;
  long it=0;
  while(now()<tlim){
    it++;
    int L;
    if(bestlen>10 && (rand()%4)){ // ILS
      int k=rand()% (bestlen<40?bestlen:40);
      L=bestlen-k; if(L<1)L=1;
      memcpy(p,bp,sizeof(int)*L);
      setprefix(L);
    } else {
      p[0]=rand()%N; L=1; setprefix(1);
    }
    L=extend_rand(L,mode);
    if(L>bestlen){bestlen=L; memcpy(bp,p,sizeof(int)*L);}
  }
  printf("best %d iters %ld\n",bestlen,it);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bp[i]; fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
  return 0;
}
