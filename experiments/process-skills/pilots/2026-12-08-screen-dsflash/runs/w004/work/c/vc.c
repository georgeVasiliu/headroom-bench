#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXV 600
int N,V;
int *heA,*heB,*heC; int nhe, caphe;
int *vstart,*vlist;
int inc[MAXV], G[MAXV], L[MAXV];
int *cnt;
int unc;
int bestS[MAXV], bestsize;
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int id(int x,int y){return x*N+y;}
void addhe(int a,int b,int c){ if(nhe==caphe){caphe=caphe?caphe*2:1024; heA=realloc(heA,caphe*4);heB=realloc(heB,caphe*4);heC=realloc(heC,caphe*4);} heA[nhe]=a;heB[nhe]=b;heC[nhe]=c;nhe++; }
static inline void touch_add(int h,int old){
  int a=heA[h],b=heB[h],c=heC[h];
  if(old==0){ G[a]--;G[b]--;G[c]--; }
  if(old==0||old==1){ L[a]++;L[b]++;L[c]++; }
}
static inline void touch_rem(int h,int old){
  int a=heA[h],b=heB[h],c=heC[h];
  if(old==1){ G[a]++;G[b]++;G[c]++; }
  if(old==1||old==2){ L[a]--;L[b]--;L[c]--; }
}
void do_add(int v){
  inc[v]=1;
  for(int k=vstart[v];k<vstart[v+1];k++){int h=vlist[k]; int old=cnt[h]; if(old==0) unc--; cnt[h]=old+1; touch_add(h,old);}
}
void do_rem(int v){
  inc[v]=0;
  for(int k=vstart[v];k<vstart[v+1];k++){int h=vlist[k]; int old=cnt[h]; cnt[h]=old-1; if(old==1) unc++; touch_rem(h,old);}
}
void move_to(int v){ /* toggle to make inc[v] = 1 */
  if(!inc[v]) do_add(v); 
}
void write_best(char*fn){
  FILE*f=fopen(fn,"w");
  fprintf(f,"%d\n",bestsize);
  for(int y=0;y<N;y++)for(int x=0;x<N;x++) if(bestS[id(x,y)]) fprintf(f,"%d %d\n",x,y);
  fclose(f);
}
int main(int argc,char**argv){
    N=atoi(argv[1]); V=N*N;
    int seed=argc>2?atoi(argv[2]):1;
    double tlimit=argc>3?atof(argv[3]):10.0;
    char *outfn=argc>4?argv[4]:"/work/c/best.txt";
    rngs=88172645463325252ULL ^ (seed*2654435761ULL+999ULL);
    nhe=0;caphe=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
        if(dx==0&&dy==0) continue;
        int ax=x+2*dx, ay=y+2*dy, bx=x-dx, by=y-dy;
        if(ax<0||ax>=N||ay<0||ay>=N) continue;
        if(bx<0||bx>=N||by<0||by>=N) continue;
        addhe(id(x,y),id(ax,ay),id(bx,by));
      }
    }
    cnt=calloc(nhe,sizeof(int));
    int *deg=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){deg[heA[h]]++;deg[heB[h]]++;deg[heC[h]]++;}
    vstart=malloc(sizeof(int)*(V+1)); vstart[0]=0;
    for(int v=0;v<V;v++) vstart[v+1]=vstart[v]+deg[v];
    vlist=malloc(sizeof(int)*vstart[V]);
    int *fc=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){vlist[vstart[heA[h]]+fc[heA[h]]++]=h;vlist[vstart[heB[h]]+fc[heB[h]]++]=h;vlist[vstart[heC[h]]+fc[heC[h]]++]=h;}
    fprintf(stderr,"N=%d V=%d he=%d\n",N,V,nhe);
    bestsize=-1;
    clock_t t0=clock();
    int order[MAXV];
    int restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
      restarts++;
      /* build cover: all in, then greedily remove */
      for(int v=0;v<V;v++){inc[v]=1; order[v]=v;}
      for(int i=V-1;i>0;i--){int j=rndi(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
      memset(cnt,0,nhe*sizeof(int)); unc=0;
      for(int h=0;h<nhe;h++){cnt[h]=3;} /* all in C -> all covered */
      unc=0;
      /* G[v] = #edges with cnt==0 = 0 ; L[v]=#edges with cnt==1=0 */
      memset(G,0,sizeof(int)*V); memset(L,0,sizeof(int)*V);
      for(int i=0;i<V;i++){int v=order[i]; if(L[v]==0){ do_rem(v);} }
      /* now C minimal cover; |C| = number in */
      int csize=0; for(int v=0;v<V;v++) csize+=inc[v];
      /* record */
      int s=V-csize;
      if(s>bestsize){ bestsize=s; for(int v=0;v<V;v++) bestS[v]=!inc[v]; fprintf(stderr,"rs=%d size=%d\n",restarts,bestsize); write_best(outfn);}
      /* now try to reduce */
      int target=csize-1;
      long steps=0;
      while(target>=0){
        /* reduce C to target: remove random vertices from C */
        while(1){ int csize2=0; for(int v=0;v<V;v++) csize2+=inc[v]; if(csize2<=target) break; 
          int v; do{v=rndi(V);}while(!inc[v]); do_rem(v); }
        /* look for v not in C with G[v] maximal to rebalance: not needed */
        /* swap loop */
        long limit=200000; long st=0;
        int lastv=-1;
        while(unc>0 && st<limit){
          /* pick random uncovered edge */
          int h=-1; int tries=0;
          while(tries<2000){ int hh=rndi(nhe); if(cnt[hh]==0){h=hh;break;} tries++; }
          if(h<0){ for(int hh=0;hh<nhe;hh++) if(cnt[hh]==0){h=hh;break;} }
          if(h<0) break;
          /* choose v in h not in C with max G */
          int a=heA[h],b=heB[h],c=heC[h];
          int cand[3],nc=0;
          if(!inc[a])cand[nc++]=a; if(!inc[b])cand[nc++]=b; if(!inc[c])cand[nc++]=c;
          if(nc==0){ printf("ERR\n"); return 1; }
          int bv=cand[rndi(nc)], bg=G[bv];
          for(int i=0;i<nc;i++){ if(G[cand[i]]>bg){bg=G[cand[i]];bv=cand[i];} else if(G[cand[i]]==bg&&rndi(2)) bv=cand[i]; }
          do_add(bv);
          /* choose u in C, u!=bv, min L (prefer not lastv) */
          int bu=-1, bl=1<<30;
          for(int v=0;v<V;v++){ if(!inc[v]||v==bv) continue; int lv=L[v]; if(lv<bl){bl=lv;bu=v;} else if(lv==bl&&rndi(2)) bu=v; }
          if(bu>=0) do_rem(bu);
          st++;
          if(unc==0){ if(V-(target)<0) break; break; }
        }
        if(unc==0){
          int s2=V-0; int cs=0; for(int v=0;v<V;v++) cs+=inc[v]; s2=V-cs;
          if(s2>bestsize){bestsize=s2; for(int v=0;v<V;v++) bestS[v]=!inc[v]; fprintf(stderr,"rs=%d size=%d\n",restarts,bestsize); write_best(outfn);}
          target--;
        } else break; /* failed to reach target: restart */
      }
    }
    fprintf(stderr,"final best=%d restarts=%d\n",bestsize,restarts);
    return 0;
}
