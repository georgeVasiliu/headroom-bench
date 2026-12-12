#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int P[800], pos[N];
static int bestP[800], bestL=0;
static int L=0;
static unsigned long long rng;
static inline unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z);
    nbr[v][0]=idx((x+1)%NX,y,z);
    nbr[v][1]=idx((x+NX-1)%NX,y,z);
    nbr[v][2]=idx(x,(y+1)%NY,z);
    nbr[v][3]=idx(x,(y+NY-1)%NY,z);
    nbr[v][4]=idx(x,y,(z+1)%NZ);
    nbr[v][5]=idx(x,y,(z+NZ-1)%NZ);
  }
}

void savebest(const char* fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestL;i++){
    int v=bestP[i];
    int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void setbest(void){
  if(L>bestL){ bestL=L; memcpy(bestP,P,sizeof(int)*L); savebest("/work/best.txt"); }
}

int tail_move(void){
  int v=P[L-1];
  int cand[6], nc=0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(pos[w]<0) cand[nc++]=w; }
  if(!nc) return 0;
  int x=cand[rnd(nc)];
  int best=-1;
  for(int k=0;k<6;k++){ int w=nbr[x][k]; int p=pos[w]; if(p>=0&&p<L-1&&p>best) best=p; }
  for(int k=0;k<=best;k++) pos[P[k]]=-1;
  int nl=L-best;
  for(int k=0;k<nl-1;k++){ int q=P[best+1+k]; P[k]=q; pos[q]=k; }
  P[nl-1]=x; pos[x]=nl-1;
  L=nl;
  return 1;
}

int head_move(void){
  int v=P[0];
  int cand[6], nc=0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(pos[w]<0) cand[nc++]=w; }
  if(!nc) return 0;
  int x=cand[rnd(nc)];
  int mn=L;
  for(int k=0;k<6;k++){ int w=nbr[x][k]; int p=pos[w]; if(p>0&&p<mn) mn=p; }
  for(int k=mn;k<L;k++) pos[P[k]]=-1;
  for(int k=mn-1;k>=0;k--){ int q=P[k]; P[k+1]=q; pos[q]=k+1; }
  P[0]=x; pos[x]=0; L=mn+1;
  return 1;
}

/* extend greedily at both ends: neighbor with no other path neighbours */
int greedy_extend(void){
  int grew=0, again=1;
  while(again){
    again=0;
    /* tail */
    int v=P[L-1];
    for(int k=0;k<6;k++){
      int w=nbr[v][k];
      if(pos[w]>=0) continue;
      int ok=1;
      for(int j=0;j<6;j++){ int u=nbr[w][j]; if(u!=v && pos[u]>=0){ ok=0; break; } }
      if(ok){ P[L]=w; pos[w]=L; L++; grew=1; again=1; break; }
    }
    if(again) continue;
    /* head */
    v=P[0];
    for(int k=0;k<6;k++){
      int w=nbr[v][k];
      if(pos[w]>=0) continue;
      int ok=1;
      for(int j=0;j<6;j++){ int u=nbr[w][j]; if(u!=v && pos[u]>=0){ ok=0; break; } }
      if(ok){
        for(int k2=L-1;k2>=0;k2--){ int q=P[k2]; P[k2+1]=q; pos[q]=k2+1; }
        P[0]=w; pos[w]=0; L++; grew=1; again=1; break;
      }
    }
  }
  return grew;
}

void reverse_path(void){
  for(int i=0;i<L/2;i++){ int a=P[i],b=P[L-1-i]; P[i]=b; P[L-1-i]=a; }
  for(int i=0;i<L;i++) pos[P[i]]=i;
}

void random_start(int len){
  memset(pos,-1,sizeof(pos));
  int v=rnd(N);
  P[0]=v; pos[v]=0; L=1;
  greedy_extend();
  (void)len;
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 20.0;
  rng = argc>2? strtoull(argv[2],0,10) : 12345;
  if(!rng) rng=1;
  build();
  clock_t t0=clock();
  long long moves=0;
  memset(pos,-1,sizeof(pos));
  random_start(0);
  while(1){
    if((moves&65535)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
    }
    int r=rnd(100);
    if(r<45) tail_move();
    else if(r<90) head_move();
    else reverse_path();
    moves++;
    if(L>bestL){ setbest(); greedy_extend(); if(L>bestL) setbest(); }
    if((moves&1023)==0){
      /* occasionally restart */
      if(rnd(1000)==0){
        if(bestL>0 && rnd(2)==0){ memset(pos,-1,sizeof(pos)); memcpy(P,bestP,sizeof(int)*bestL); L=bestL; for(int i=0;i<L;i++)pos[P[i]]=i; }
        else random_start(0);
      }
    }
  }
  fprintf(stderr,"best=%d moves=%lld\n",bestL,moves);
  savebest("/work/best.txt");
  printf("BEST %d\n",bestL);
  return 0;
}
