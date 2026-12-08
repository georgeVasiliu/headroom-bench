#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
/* S = {3u+a : u in U subset of [0,7]^2, a in A} ; find max |A|*|U| valid */
int mask;
int nv=64;
int eA[80000],eB[80000],eC[80000]; int ne=0;
int sel[64], vin[64];
unsigned long long rngs=123456789ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int id(int x,int y){ return (x<0||x>7||y<0||y>7)?-1: x*8+y; }
int main(int argc,char**argv){
  mask=atoi(argv[1]);
  double tlimit=argc>2?atof(argv[2]):2.0;
  for(int ux=0;ux<8;ux++)for(int uy=0;uy<8;uy++)
  for(int vx=0;vx<8;vx++)for(int vy=0;vy<8;vy++){
    if(ux==vx&&uy==vy) continue;
    for(int ax=0;ax<3;ax++)for(int ay=0;ay<3;ay++){
      if(!(mask>>(ax*3+ay)&1)) continue;
      int wx=(ux+2*vx+ax)/3, wy=(uy+2*vy+ay)/3;
      int w=id(wx,wy); if(w<0) continue;
      int u=id(ux,uy), v=id(vx,vy);
      eA[ne]=u;eB[ne]=v;eC[ne]=w; ne++;
      if(ne>=79999){printf("overflow\n");return 1;}
    }
  }
  /* dedupe not needed; local search */
  int best=-1; int bestU[64];
  clock_t t0=clock();
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    memset(sel,0,sizeof sel);
    /* greedy random order fill */
    int ord[64]; for(int i=0;i<64;i++) ord[i]=i;
    for(int i=63;i>0;i--){int j=rndi(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
    int sz=0;
    for(int i=0;i<64;i++){ int v=ord[i]; int ok=1;
      for(int e=0;e<ne;e++){ if((eA[e]==v||eB[e]==v||eC[e]==v)){ 
         int cnt=sel[eA[e]]+sel[eB[e]]+sel[eC[e]]; if(cnt==2){ok=0;break;} } }
      if(ok){sel[v]=1;sz++;}
    }
    if(sz>best){best=sz; memcpy(bestU,sel,sizeof sel);}
    /* local search: ruin & recreate */
    for(int it=0;it<20000;it++){
      /* ruin: remove random 1-6 */
      int k=1+rndi(6);
      for(int i=0;i<k;i++){int v=rndi(64); if(sel[v]){sel[v]=0;sz--;}}
      /* recreate greedily in random order */
      int ord2[64]; for(int i=0;i<64;i++) ord2[i]=i;
      for(int i=63;i>0;i--){int j=rndi(i+1);int t=ord2[i];ord2[i]=ord2[j];ord2[j]=t;}
      for(int i=0;i<64;i++){ int v=ord2[i]; if(sel[v]) continue; int ok=1;
        for(int e=0;e<ne;e++){ if(eA[e]==v||eB[e]==v||eC[e]==v){ int cnt=sel[eA[e]]+sel[eB[e]]+sel[eC[e]]; if(cnt==2){ok=0;break;} } }
        if(ok){sel[v]=1;sz++;}
      }
      if(sz>best){best=sz; memcpy(bestU,sel,sizeof sel);}
      if(sz<best-2){ /* restore best */
        memcpy(sel,bestU,sizeof sel); sz=0; for(int v=0;v<64;v++) sz+=sel[v];
      }
    }
  }
  int ac=0; for(int i=0;i<9;i++) if(mask>>i&1) ac++;
  printf("mask=%d |A|=%d bestU=%d total=%d\n",mask,ac,best,ac*best);
  return 0;
}
