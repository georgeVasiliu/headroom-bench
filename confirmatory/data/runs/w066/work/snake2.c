#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 504
static int adj[N][6];
static uint64_t occ[8];
static int best[N], bestm;
static int rndstate;
static int RANDQ = 0; /* percent chance to pick uniformly among valid */

static inline unsigned rnd(){ rndstate ^= rndstate<<13; rndstate ^= rndstate>>17; rndstate ^= rndstate<<5; return (unsigned)rndstate; }
static inline int inS(int v){return (int)((occ[v>>6]>>(v&63))&1ULL);}
static inline void setS(int v){occ[v>>6]|=1ULL<<(v&63);}
static inline void clrS(int v){occ[v>>6]&=~(1ULL<<(v&63));}
static inline int vid(int x,int y,int z){return x*72+y*9+z;}

static void buildgraph(){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=vid(x,y,z), k=0;
    adj[v][k++]=vid((x+1)%7,y,z); adj[v][k++]=vid((x+6)%7,y,z);
    adj[v][k++]=vid(x,(y+1)%8,z); adj[v][k++]=vid(x,(y+7)%8,z);
    adj[v][k++]=vid(x,y,(z+1)%9); adj[v][k++]=vid(x,y,(z+8)%9);
  }
}

static inline int cntS(int v){int c=0;for(int i=0;i<6;i++) c+=inS(adj[v][i]); return c;}
static int freeDeg(int u){
  int c=0;
  for(int i=0;i<6;i++){int w=adj[u][i]; if(!inS(w) && cntS(w)==0) c++;}
  return c;
}
static int pick(int v){
  int bestf=999, cand[6], nc=0;
  for(int i=0;i<6;i++){
    int u=adj[v][i];
    if(inS(u)) continue;
    if(cntS(u)!=1) continue;
    if((int)(rnd()%100) < RANDQ){ cand[nc++]=u; continue; }
    int f=freeDeg(u);
    if(f<bestf){bestf=f;nc=0;cand[nc++]=u;}
    else if(f==bestf) cand[nc++]=u;
  }
  if(!nc) return -1;
  return cand[rnd()%nc];
}
static int grow(int *p,int m){
  for(;;){
    int v=p[m-1], u=pick(v);
    if(u>=0){ p[m++]=u; setS(u); continue; }
    v=p[0]; u=pick(v);
    if(u>=0){ memmove(p+1,p,m*sizeof(int)); p[0]=u; setS(u); m++; continue; }
    break;
  }
  return m;
}

static void savecsv(const char*fn,int *p,int m){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<m;i++){int v=p[i]; fprintf(f,"%d %d %d\n",v/72,(v%72)/9,v%9);}
  fclose(f);
}

static int cur[2*N], curm;
static int tmp[2*N];

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rndstate = argc>2? (unsigned)atoi(argv[2]) : 12345;
  RANDQ = argc>3? atoi(argv[3]) : 0;
  int K = argc>4? atoi(argv[4]) : 12;
  buildgraph();
  clock_t t0=clock();
  long iters=0;
  memset(occ,0,sizeof(occ));
  int s=rnd()%N; cur[0]=s; setS(s); curm=grow(cur,1);
  bestm=curm; memcpy(best,cur,curm*sizeof(int));
  while(1){
    if((iters&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
    iters++;
    if((int)(rnd()%1000)<30){
      /* restart */
      memset(occ,0,sizeof(occ));
      int st=rnd()%N; cur[0]=st; setS(st); curm=grow(cur,1);
    } else {
      memcpy(tmp,cur,curm*sizeof(int));
      int k = 1 + (int)(rnd()%K);
      if(k>curm) k=curm;
      int nm=curm-k;
      for(int i=nm;i<curm;i++) clrS(tmp[i]);
      nm=grow(tmp,nm);
      if(nm>=curm){
        memcpy(cur,tmp,nm*sizeof(int)); curm=nm;
        if(nm>bestm){ bestm=nm; memcpy(best,cur,nm*sizeof(int)); fprintf(stderr,"iter %ld best=%d\n",iters,bestm); }
      } else {
        /* revert occ */
        for(int i=nm;i<curm;i++) clrS(tmp[i]);
        for(int i=0;i<curm;i++) setS(cur[i]);
      }
    }
    if(curm>bestm){ bestm=curm; memcpy(best,cur,curm*sizeof(int)); }
  }
  fprintf(stderr,"iters=%ld best=%d\n",iters,bestm);
  savecsv("/work/best.txt",best,bestm);
  printf("SCORE %d\n",bestm);
  return 0;
}
