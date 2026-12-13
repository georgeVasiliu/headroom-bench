#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int nb[N][6];
int pos[N], cnt[N], path[N];
int best[N], bestlen=0;
int len;
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; c[0]=x;c[1]=y;c[2]=z;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
void addv(int w){pos[w]=len;path[len++]=w;for(int i=0;i<6;i++)cnt[nb[w][i]]++;}
void remlast(){int w=path[--len];pos[w]=-1;for(int i=0;i<6;i++)cnt[nb[w][i]]--;}
void reset(){len=0;memset(pos,-1,sizeof(pos));memset(cnt,0,sizeof(cnt));}
void savebest(){
  if(len>bestlen){bestlen=len;memcpy(best,path,sizeof(int)*len);
    FILE*f=fopen("/work/best.txt","w");for(int i=0;i<len;i++){int c[3];coords(path[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);
    fprintf(stderr,"best %d\n",bestlen);
  }
}
int candidates(int e,int*out){
  int k=0;
  for(int i=0;i<6;i++){int w=nb[e][i];if(pos[w]<0&&cnt[w]==1)out[k++]=w;}
  return k;
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  double secs = argc>1?atof(argv[1]):20.0;
  rngstate ^= (unsigned long long)time(NULL)*1000003ULL;
  clock_t t0=clock();
  long long iters=0;
  int cand[6],cand2[6];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    // iterated local search run
    reset();
    int start=rnd(N);
    addv(start);
    int kick=0;
    while(1){
      iters++;
      int e0=path[0], e1=path[len-1];
      int k0=candidates(e0,cand);
      int k1=candidates(e1,cand2);
      if(k0==0&&k1==0){
        savebest();
        if(len>=N) break;
        // kick: remove random tail
        int k=1+rnd(40);
        if(k>len-1) k=len-1;
        if(k<1)k=1;
        for(int i=0;i<k;i++)remlast();
        // sometimes restart
        if((rnd(1000))<3){ reset(); addv(rnd(N)); }
        kick++;
        continue;
      }
      int endsel;
      if(k0==0)endsel=1; else if(k1==0)endsel=0;
      else endsel = (k0<=k1)?0:1;
      // maybe randomize: with 10% pick other
      if(k0&&k1&&rnd(10)==0)endsel^=1;
      int e = endsel?e1:e0;
      int*cc = endsel?cand2:cand;
      int kk = endsel?k1:k0;
      int w;
      if(kk==1) w=cc[0];
      else {
        // choose candidate with fewest onward options (lookahead) mostly
        int bestw=cc[0],bestscore=999;
        for(int j=0;j<kk;j++){
          int ww=cc[j];
          // temporarily add to count options
          pos[ww]=len; // pretend
          int sc=0;
          for(int t=0;t<6;t++){int u=nb[ww][t];if(pos[u]<0&&cnt[u]==1)sc++;}
          pos[ww]=-1;
          if(sc<bestscore){bestscore=sc;bestw=ww;}
        }
        if(rnd(4)==0) bestw=cc[rnd(kk)];
        w=bestw;
      }
      addv(w);
    }
  }
  savebest();
  fprintf(stderr,"iters %lld best %d\n",iters,bestlen);
  return 0;
}
