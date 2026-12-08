#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define MAXV 600
int N,V;
int *heA,*heB,*heC; int nhe, caphe;
int *vstart,*vlist;
int state[MAXV], tabu[MAXV];
int bestsize; int bestset[MAXV];
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int id(int x,int y){return x*N+y;}
void addhe(int a,int b,int c){ if(nhe==caphe){caphe=caphe?caphe*2:1024; heA=realloc(heA,caphe*4);heB=realloc(heB,caphe*4);heC=realloc(heC,caphe*4);} heA[nhe]=a;heB[nhe]=b;heC[nhe]=c;nhe++; }
int cursize;
int confl[MAXV]; int nconfl;
int confset(int v){
   nconfl=0;
   for(int k=vstart[v];k<vstart[v+1];k++){int h=vlist[k];
     int a=heA[h],b=heB[h],c=heC[h];
     int x,y;
     if(a==v){x=b;y=c;} else if(b==v){x=a;y=c;} else {x=a;y=b;}
     if(state[x]&&state[y]){
       int f=0; for(int i=0;i<nconfl;i++) if(confl[i]==x||confl[i]==y) f=1;
       if(!f){ confl[nconfl++]=x; confl[nconfl++]=y; }
       else { for(int i=0;i<nconfl;i++) if(confl[i]!=x&&confl[i]!=y) {} }
     }
   }
   if(nconfl) return 1; return 0;
}
void fillgreedy(){
   int improved=1;
   while(improved){ improved=0;
     int start=rndi(V);
     for(int i=0;i<V;i++){ int v=(start+i)%V; if(state[v]) continue;
        if(!confset(v)){ state[v]=1; cursize++; improved=1; }
     }
   }
}
int main(int argc,char**argv){
    N=atoi(argv[1]); V=N*N;
    int iters = argc>2?atoi(argv[2]):500000;
    int seed = argc>3?atoi(argv[3]):12345;
    rngs = 88172645463325252ULL ^ (seed*2654435761ULL+1);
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
    int *deg=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){ deg[heA[h]]++;deg[heB[h]]++;deg[heC[h]]++; }
    vstart=malloc(sizeof(int)*(V+1)); vstart[0]=0;
    for(int v=0;v<V;v++) vstart[v+1]=vstart[v]+deg[v];
    vlist=malloc(sizeof(int)*vstart[V]);
    int *fillc=calloc(V,sizeof(int));
    for(int h=0;h<nhe;h++){ vlist[vstart[heA[h]]+fillc[heA[h]]++]=h; vlist[vstart[heB[h]]+fillc[heB[h]]++]=h; vlist[vstart[heC[h]]+fillc[heC[h]]++]=h; }
    fprintf(stderr,"N=%d V=%d he=%d\n",N,V,nhe);
    bestsize=-1;
    int R=argc>4?atoi(argv[4]):10;
    for(int restart=0; restart<R; restart++){
      memset(state,0,sizeof(int)*V); cursize=0; memset(tabu,0,sizeof(int)*V);
      fillgreedy();
      if(cursize>bestsize){bestsize=cursize; memcpy(bestset,state,sizeof(int)*V);}
      for(int it=0; it<iters; it++){
        int bestv=-1, bestcn=99;
        int start=rndi(V);
        for(int i=0;i<V;i++){
          int v=(start+i)%V; if(state[v]||tabu[v]) continue;
          if(!confset(v)){ bestv=v; bestcn=0; break; }
          if(nconfl<bestcn){bestcn=nconfl; bestv=v; }
        }
        if(bestv<0){ for(int v=0;v<V;v++) tabu[v]=0; continue; }
        if(bestcn>0){
           for(int k=0;k<bestcn;k++){ int u=confl[k]; if(state[u]){state[u]=0; cursize--; tabu[u]=8+rndi(5);} }
        }
        state[bestv]=1; cursize++;
        { int improved=1; int guard=0;
          while(improved&&guard<60){ improved=0; guard++;
            int s2=rndi(V);
            for(int i=0;i<V;i++){int v=(s2+i)%V; if(state[v])continue;
               if(!confset(v)){state[v]=1;cursize++;improved=1;} }
          }
        }
        if(cursize>bestsize){bestsize=cursize; memcpy(bestset,state,sizeof(int)*V);}
        for(int v=0;v<V;v++) if(tabu[v]) tabu[v]--;
      }
      fprintf(stderr,"restart %d best=%d\n",restart,bestsize);
    }
    printf("BEST %d\n",bestsize);
    for(int y=0;y<N;y++){ for(int x=0;x<N;x++) if(bestset[id(x,y)]) printf("%d %d\n",x,y); }
    return 0;
}
