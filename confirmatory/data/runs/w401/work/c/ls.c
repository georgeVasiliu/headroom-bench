#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 504
#include "adj.h"
int cnt[N]; char in[N];
int path[1100]; int f, b;
int best, bestpath[N];
uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint(int n){ return (int)(rnd()%n); }
static void savebest(){
  FILE*fp=fopen("best.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(fp,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(fp);
}
static inline void add(int w){ in[w]=1; for(int k=0;k<6;k++){int u=ADJ[w][k]; if(!in[u])cnt[u]++;} }
static inline void rem(int w){ in[w]=0; for(int k=0;k<6;k++){int u=ADJ[w][k]; if(!in[u])cnt[u]--;} cnt[w]=1; }
static inline int cc(int e){ int c=0; for(int k=0;k<6;k++){int w=ADJ[e][k]; if(!in[w]&&cnt[w]==1)c++;} return c; }
static void setbest(){
  int len=b-f+1;
  if(len>best){ best=len; memcpy(bestpath,path+f,len*sizeof(int)); savebest(); }
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int mode = argc>2?atoi(argv[2]):0;
  rs ^= (uint64_t)(argc>3?atoll(argv[3]):1)*0x9E3779B97F4A7C15ULL;
  best=0;
  clock_t t0=clock();
  long long iters=0;
  while(1){
    if((iters&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tl) break; }
    iters++;
    // fresh start
    memset(in,0,sizeof in); memset(cnt,0,sizeof cnt);
    f=b=550;
    int s=rint(N); path[f]=s; add(s);
    int perturb=0;
    while(1){
      // greedy extension loop
      int stuck=0;
      while(1){
        int cA=cc(path[f]), cB=cc(path[b]);
        if(cA==0&&cB==0){stuck=1;break;}
        // build candidate list with scores
        int cand[16], sc[16], nc=0;
        for(int t=0;t<2;t++){
          int e = t?path[b]:path[f];
          for(int k=0;k<6;k++){
            int w=ADJ[e][k];
            if(in[w]||cnt[w]!=1) continue;
            add(w);
            int s2 = cc(w);
            rem(w);
            cand[nc]=w*2+t; sc[nc]=s2; nc++;
          }
        }
        // choose: minimize onward count with random tiebreak (warnsdorff)
        int bestsc=1000, bi=-1, tie=0;
        for(int i=0;i<nc;i++){ if(sc[i]<bestsc){bestsc=sc[i];} }
        // collect those with sc==bestsc, pick random; with prob 1/4 pick random overall
        if(rint(4)==0){ bi=rint(nc);} 
        else { int cnt2=0; for(int i=0;i<nc;i++) if(sc[i]==bestsc) cnt2++; int pick=rint(cnt2); for(int i=0;i<nc;i++) if(sc[i]==bestsc){ if(pick==0){bi=i;break;} pick--; } }
        int w=cand[bi]/2, t=cand[bi]%2;
        add(w);
        if(t==0) path[--f]=w; else path[++b]=w;
      }
      setbest();
      if(perturb++>200) break;
      // ruin: remove k from a random end
      int len=b-f+1;
      int k=1+rint(1+ (mode==0? 8 : 25));
      if(k>len-1) k=len-1;
      if(k<1) break;
      int side=rint(2);
      for(int i=0;i<k;i++){
        if(side==0){ rem(path[f]); f++; } else { rem(path[b]); b--; }
      }
    }
  }
  fprintf(stderr,"iters %lld best %d\n",iters,best);
  return 0;
}
