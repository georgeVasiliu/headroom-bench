#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
int pos[N],cnt[N],p[N],bp[N];
int bestlen=0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void build_graph(){int dims[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z,k=0,c[3]={x,y,z};
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){int w[3]={c[0],c[1],c[2]};w[d]=(w[d]+s+dims[d])%dims[d];nb[v][k++]=(w[0]*8+w[1])*9+w[2];}
  }}
void save(){FILE*f=fopen("best.txt","w");for(int i=0;i<bestlen;i++){int v=bp[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}fclose(f);}
int Po[N],C[N];
int greedy(int L,int c,int pol){
  while(1){
    int cand[6],nc=0;
    for(int j=0;j<6;j++){int u=nb[c][j]; if(Po[u]==-1&&C[u]==1)cand[nc++]=u;}
    if(!nc)return L;
    int pick=0;
    if(pol==0)pick=rand()%nc;
    else{int bd=99,ti=0;
      for(int t=0;t<nc;t++){int u=cand[t],d=0;for(int j=0;j<6;j++){int w=nb[u][j];if(Po[w]==-1&&C[w]==0)d++;}
        if(d<bd){bd=d;pick=t;ti=1;}else if(d==bd){ti++;if(rand()%ti==0)pick=t;}}
    }
    int u=cand[pick];Po[u]=L;for(int j=0;j<6;j++){int w=nb[u][j];if(Po[w]==-1)C[w]++;}
    c=u;L++;
  }
}
int main(int argc,char**argv){
  double sec=argc>1?atof(argv[1]):10;
  int pol=argc>2?atoi(argv[2]):1;
  srand(argc>3?atoi(argv[3]):1);
  build_graph();double tl=now()+sec;long it=0;
  while(now()<tl){ it++;
    int L=1; memset(pos,-1,sizeof(pos));memset(cnt,0,sizeof(cnt));
    int st; 
    if(bestlen>10&&(rand()%2)){int k=rand()%(bestlen<50?bestlen:50);L=bestlen-k;if(L<1)L=1;memcpy(p,bp,sizeof(int)*L);
      for(int i=0;i<L;i++)pos[p[i]]=i;
      for(int i=0;i<L;i++)for(int j=0;j<6;j++){int w=nb[p[i]][j];if(pos[w]==-1)cnt[w]++;}
    } else {st=rand()%N;p[0]=st;pos[st]=0;for(int j=0;j<6;j++)cnt[nb[st][j]]++;}
    while(1){
      int c=p[L-1];int cand[6],nc=0;
      for(int j=0;j<6;j++){int u=nb[c][j];if(pos[u]==-1&&cnt[u]==1)cand[nc++]=u;}
      if(!nc)break;
      int bsc=-1,bm=-1;
      for(int t=0;t<nc;t++){int u=cand[t];
        memcpy(Po,pos,sizeof(pos));memcpy(C,cnt,sizeof(cnt));
        Po[u]=L;for(int j=0;j<6;j++){int w=nb[u][j];if(Po[w]==-1)C[w]++;}
        int sc=greedy(L+1,u,pol);
        if(sc>bsc){bsc=sc;bm=u;}
      }
      int u=bm;p[L]=u;pos[u]=L;for(int j=0;j<6;j++){int w=nb[u][j];if(pos[w]==-1)cnt[w]++;}
      L++;
    }
    if(L>bestlen){bestlen=L;memcpy(bp,p,sizeof(int)*L);save();}
  }
  printf("best %d iters %ld\n",bestlen,it);save();return 0;
}
