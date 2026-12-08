#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#define MAXV 600
int N,V;
int *heA,*heB,*heC; int nhe, caphe;
int *vstart,*vlist;
int sel[MAXV], cnt[MAXV*3000], cd[MAXV], tabu[MAXV];
int bestsize; int bestset[MAXV];
int cursize;
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int id(int x,int y){return x*N+y;}
void addhe(int a,int b,int c){ if(nhe==caphe){caphe=caphe?caphe*2:1024; heA=realloc(heA,caphe*4);heB=realloc(heB,caphe*4);heC=realloc(heC,caphe*4);} heA[nhe]=a;heB[nhe]=b;heC[nhe]=c;nhe++; }
int *hcntbase;
int *cntptr;
static inline int* hget(int h){ return &cnt[h]; }
/* use flat cnt array of size nhe */
int *HC;
static inline void third2(int h,int v,int *o1,int *o2){
  int a=heA[h],b=heB[h],c=heC[h];
  if(a==v){*o1=b;*o2=c;} else if(b==v){*o1=a;*o2=c;} else {*o1=a;*o2=b;}
}
void do_add(int v){
  sel[v]=1; cursize++;
  for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; HC[h]++;
    if(HC[h]==2){ int x,y; third2(h,v,&x,&y); int u = sel[x]?y:x; if(!sel[u]) cd[u]++; }
  }
}
void do_rem(int v){
  sel[v]=0; cursize--;
  for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; HC[h]--;
    if(HC[h]==1){ int x,y; third2(h,v,&x,&y); int u = sel[x]?y:x; if(!sel[u]) cd[u]--; }
  }
}
void fillgreedy(){
   int improved=1; 
   while(improved){ improved=0;
     int start=rndi(V);
     for(int i=0;i<V;i++){ int v=(start+i)%V; if(sel[v]||cd[v]) continue;
        do_add(v); improved=1; }
   }
}
int main(int argc,char**argv){
    N=atoi(argv[1]); V=N*N;
    int seed=argc>2?atoi(argv[2]):1;
    double tlimit = argc>3?atof(argv[3]):10.0;
    rngs = 88172645463325252ULL ^ (seed*2654435761ULL+12345ULL);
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
    HC=calloc(nhe,sizeof(int));
    int *deg=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){ deg[heA[h]]++;deg[heB[h]]++;deg[heC[h]]++; }
    vstart=malloc(sizeof(int)*(V+1)); vstart[0]=0;
    for(int v=0;v<V;v++) vstart[v+1]=vstart[v]+deg[v];
    vlist=malloc(sizeof(int)*vstart[V]);
    int *fillc=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){ vlist[vstart[heA[h]]+fillc[heA[h]]++]=h; vlist[vstart[heB[h]]+fillc[heB[h]]++]=h; vlist[vstart[heC[h]]+fillc[heC[h]]++]=h; }
    fprintf(stderr,"N=%d V=%d he=%d\n",N,V,nhe);
    bestsize=-1;
    /* time-based */
    clock_t t0=clock();
    long iters=0;
    int *cover=calloc(MAXV*3,sizeof(int));
    while(1){
      if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
      memset(sel,0,sizeof(int)*V); memset(HC,0,nhe*sizeof(int)); memset(cd,0,sizeof(int)*V); memset(tabu,0,sizeof(int)*V);
      cursize=0; fillgreedy();
      if(cursize>bestsize){bestsize=cursize; memcpy(bestset,sel,sizeof(int)*V);}
      for(int step=0; step<200000; step++){
        /* choose outside vertex with min cd, random among ties (collect up to some) */
        int mind=1<<30; int cand[MAXV]; int nc=0;
        for(int v=0;v<V;v++){ if(sel[v]||tabu[v]) continue;
           if(cd[v]<mind){mind=cd[v]; nc=0; cand[nc++]=v;}
           else if(cd[v]==mind && nc<200){cand[nc++]=v;}
           if(mind==0) break;
        }
        if(nc==0){ for(int v=0;v<V;v++) if(tabu[v]) tabu[v]--; continue; }
        int v=cand[rndi(nc)];
        /* gather partners to remove: for each h with HC[h]==2 containing v, partners */
        /* greedy cover */
        int ncv=0;
        for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; if(HC[h]==2){ int x,y; third2(h,v,&x,&y); cover[ncv*2]=x; cover[ncv*2+1]=y; ncv++; } }
        /* simple: count partner frequencies and remove greedily */
        while(ncv>0){
          int freq[MAXV]; /* small */
          /* count */
          int bestu=-1,bestf=0;
          for(int i=0;i<ncv;i++){ for(int j=0;j<2;j++){ int u=cover[i*2+j]; if(!sel[u]) continue; int f=0; for(int i2=0;i2<ncv;i2++) if(cover[i2*2]==u||cover[i2*2+1]==u) f++; if(f>bestf||(f==bestf&&rndi(2))){bestf=f;bestu=u;} } }
          if(bestu<0) break;
          do_rem(bestu); tabu[bestu]=5+rndi(8);
          /* compact cover: remove entries covered */
          int j2=0; for(int i=0;i<ncv;i++){ if(cover[i*2]==bestu||cover[i*2+1]==bestu) continue; cover[j2*2]=cover[i*2];cover[j2*2+1]=cover[i*2+1];j2++; }
          ncv=j2;
        }
        do_add(v);
        fillgreedy();
        if(cursize>bestsize){bestsize=cursize; memcpy(bestset,sel,sizeof(int)*V);
           fprintf(stderr,"it=%ld best=%d\n",iters,bestsize);}
        for(int u=0;u<V;u++) if(tabu[u]) tabu[u]--;
        iters++;
      }
    }
    printf("BEST %d\n",bestsize);
    for(int y=0;y<N;y++){ for(int x=0;x<N;x++) if(bestset[id(x,y)]) printf("%d %d\n",x,y); }
    return 0;
}
