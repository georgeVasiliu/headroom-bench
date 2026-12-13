#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 504
#include "adj.h"
int cnt[N]; char in[N];
int path[1100]; int f, b;
int best, bestpath[N], bestlen2;
uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(uint64_t)n); }
static void savebest(){
  FILE*fp=fopen("best.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(fp,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(fp);
}
static inline void add(int w){ in[w]=1; for(int k=0;k<6;k++){int u=ADJ[w][k]; if(!in[u])cnt[u]++;} }
static inline void rem(int w){ in[w]=0; for(int k=0;k<6;k++){int u=ADJ[w][k]; if(!in[u])cnt[u]--;} cnt[w]=1; }
static inline int cc(int e){ int c=0; for(int k=0;k<6;k++){int w=ADJ[e][k]; if(!in[w]&&cnt[w]==1)c++;} return c; }
static void setbest(){ int len=b-f+1; if(len>best){ best=len; memcpy(bestpath,path+f,len*sizeof(int)); savebest(); } }
// BFS free-region size reachable from endpoint e (free = !in && (cnt==0 || (cnt==1&&adjacent to e)))
int q[1200]; char mark[N]; int stamp[N]; int curstamp=0;
static int bfsfree(int e){
  curstamp++;
  int head=0,tail=0;
  mark[e]=1; stamp[e]=curstamp;
  q[tail++]=e;
  int cntfree=0;
  while(head<tail){
    int v=q[head++];
    for(int k=0;k<6;k++){
      int w=ADJ[v][k];
      if(in[w]||stamp[w]==curstamp) continue;
      if(cnt[w]==0 || (cnt[w]==1 && (w==0))) {} // placeholder
      if(cnt[w]==0){ stamp[w]=curstamp; q[tail++]=w; cntfree++; }
    }
  }
  return cntfree;
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int mode = argc>2?atoi(argv[2]):0;
  rs ^= (uint64_t)(argc>3?atoll(argv[3]):1)*0x9E3779B97F4A7C15ULL;
  best=0; bestlen2=0;
  clock_t t0=clock(); long long iters=0;
  while(1){
    if((iters&63)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break; }
    iters++;
    memset(in,0,sizeof in); memset(cnt,0,sizeof cnt);
    f=b=550; int s=ri(N); path[f]=s; add(s);
    int perturb=0;
    while(1){
      while(1){
        int cA=cc(path[f]), cB=cc(path[b]);
        if(cA==0&&cB==0) break;
        int cand[16], sc[16], nc=0;
        for(int t=0;t<2;t++){
          int e = t?path[b]:path[f];
          if((t==0?cA:cB)==0) continue;
          for(int k=0;k<6;k++){
            int w=ADJ[e][k];
            if(in[w]||cnt[w]!=1) continue;
            add(w);
            int s2;
            if(mode==0) s2=cc(w);           // warnsdorff min
            else if(mode==1) s2=ri(1000);   // random
            else s2=bfsfree(w);             // lookahead max
            rem(w);
            cand[nc]=w*2+t; sc[nc]=s2; nc++;
          }
        }
        int bi=-1;
        if(mode==0){ int bsc=1000; for(int i=0;i<nc;i++) if(sc[i]<bsc) bsc=sc[i];
          int c2=0; for(int i=0;i<nc;i++) if(sc[i]==bsc) c2++;
          int pick=ri(c2); for(int i=0;i<nc;i++) if(sc[i]==bsc){ if(pick==0){bi=i;break;} pick--; } }
        else if(mode==1){ bi=ri(nc); }
        else { int bsc=-1; for(int i=0;i<nc;i++) if(sc[i]>bsc) bsc=sc[i];
          int c2=0; for(int i=0;i<nc;i++) if(sc[i]==bsc) c2++;
          int pick=ri(c2); for(int i=0;i<nc;i++) if(sc[i]==bsc){ if(pick==0){bi=i;break;} pick--; } }
        int w=cand[bi]/2, t=cand[bi]%2;
        add(w); if(t==0) path[--f]=w; else path[++b]=w;
      }
      setbest();
      if(perturb++>150) break;
      int len=b-f+1;
      int k=1+ri(1+ (mode==1?20:8));
      if(k>len-1) k=len-1;
      if(k<1) break;
      int side=ri(2);
      for(int i=0;i<k;i++){ if(side==0){ rem(path[f]); f++; } else { rem(path[b]); b--; } }
    }
  }
  fprintf(stderr,"mode %d iters %lld best %d\n",mode,iters,best);
  return 0;
}
