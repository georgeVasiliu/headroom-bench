#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXV 600
int N,V;
int *heA,*heB,*heC; int nhe, caphe;
int *vstart,*vlist;
int sel[MAXV], *HC, cd[MAXV];
int bestsize; int bestset[MAXV];
int cursize;
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int id(int x,int y){return x*N+y;}
void addhe(int a,int b,int c){ if(nhe==caphe){caphe=caphe?caphe*2:1024; heA=realloc(heA,caphe*4);heB=realloc(heB,caphe*4);heC=realloc(heC,caphe*4);} heA[nhe]=a;heB[nhe]=b;heC[nhe]=c;nhe++; }
static inline void third2(int h,int v,int *o1,int *o2){
  int a=heA[h],b=heB[h],c=heC[h];
  if(a==v){*o1=b;*o2=c;} else if(b==v){*o1=a;*o2=c;} else {*o1=a;*o2=b;}
}
void do_add(int v){
  sel[v]=1; cursize++;
  for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; HC[h]++;
    if(HC[h]==2){ int x,y; third2(h,v,&x,&y); int u=sel[x]?y:x; if(!sel[u]) cd[u]++; }
  }
}
void do_rem(int v){
  sel[v]=0; cursize--;
  for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; HC[h]--;
    if(HC[h]==1){ int x,y; third2(h,v,&x,&y); int u=sel[x]?y:x; if(!sel[u]) cd[u]--; }
  }
}
void clearall(){ memset(sel,0,sizeof(int)*V); memset(HC,0,nhe*sizeof(int)); memset(cd,0,sizeof(int)*V); cursize=0; }
void fillgreedy(){
   int improved=1;
   while(improved){ improved=0;
     int start=rndi(V);
     for(int i=0;i<V;i++){ int v=(start+i)%V; if(sel[v]||cd[v]) continue; do_add(v); improved=1; }
   }
}
void savecopy(int *d){ memcpy(d,sel,sizeof(int)*V); }
void writebest(char*fn){
  FILE*f=fopen(fn,"w");
  for(int y=0;y<N;y++)for(int x=0;x<N;x++) if(bestset[id(x,y)]) fprintf(f,"%d %d\n",x,y);
  fclose(f);
}
void polish(){
  int improved=1;
  while(improved){
    improved=0;
    /* (1,0) */
    for(int v=0;v<V;v++) if(!sel[v]&&!cd[v]){ do_add(v); improved=1;
      if(cursize>bestsize){bestsize=cursize; savecopy(bestset);} }
    /* (2,1) */
    int partA[64],partB[64];
    for(int u=0;u<V;u++){ if(sel[u]) continue;
      for(int w=u+1;w<V;w++){ if(sel[w]) continue;
        /* required removals */
        int req=-1; int ok=1; int found=0;
        int cur=0; int cands[128]; int ncand=0; int mustrem=-1;
        /* edges through u with HC==2 -> both partners selected; edges through w similarly */
        int bad=0;
        for(int k=vstart[u];k<vstart[u+1]&&ok;k++){ int h=vlist[k]; 
           if(HC[h]==2){ int x,y; third2(h,u,&x,&y); /* both selected */
              if(w==x||w==y) continue; /* both u and w in h: h has 3 vertices, so if HC==2 and w in h impossible since w not selected */
              cands[ncand++]=x; cands[ncand++]=y; }
           else if(HC[h]==1){ int x,y; third2(h,u,&x,&y); int z = sel[x]? x : ((sel[y])?y:-1); int other = (z==x)?y:x; 
              if(other==w){ /* edge {u,w,z} with z selected -> must remove z */ if(mustrem>=0&&mustrem!=z) ok=0; mustrem=z; }
           }
        }
        if(!ok) continue;
        for(int k=vstart[w];k<vstart[w+1]&&ok;k++){ int h=vlist[k];
           if(HC[h]==2){ int x,y; third2(h,w,&x,&y); cands[ncand++]=x; cands[ncand++]=y; }
           else if(HC[h]==1){ int x,y; third2(h,w,&x,&y); int xS=sel[x], yS=sel[y]; if(xS||yS){ int z = xS?x:y; int other = xS?y:x;
              if(other==u){ if(mustrem>=0&&mustrem!=z) ok=0; mustrem=z; } } }
        }
        if(!ok) continue;
        /* find single vertex that hits all cands and equals mustrem if set */
        if(mustrem>=0){ int good=1; for(int i=0;i<ncand;i++) if(cands[i]!=mustrem){good=0;break;} if(!good) continue; req=mustrem; }
        else { req=-1; for(int i=0;i<ncand&&req<0;i++){ int c=cands[i]; int good=1; for(int j=0;j<ncand;j++) if(cands[j]!=c){good=0;break;} if(good) req=c; } if(req<0) continue; }
        if(req>=0 && sel[req]){
          do_rem(req); do_add(u); do_add(w); improved=1;
          if(cursize>bestsize){bestsize=cursize; savecopy(bestset);}
          if(!cd[u]||1){} 
          u=-1; break;
        }
      }
      if(u<0) break;
    }
  }
  /* final greedy */
  fillgreedy(); if(cursize>bestsize){bestsize=cursize; savecopy(bestset);}
}
int main(int argc,char**argv){
    N=atoi(argv[1]); V=N*N;
    int seed=argc>2?atoi(argv[2]):1;
    double tlimit=argc>3?atof(argv[3]):10.0;
    int maxsz=argc>4?atoi(argv[4]):8;
    char *outfn=argc>5?argv[5]:"/work/c/lns.txt";
    rngs=88172645463325252ULL ^ (seed*2654435761ULL+777ULL);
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
    bestsize=-1;
    clock_t t0=clock();
    int work[MAXV];
    clearall(); fillgreedy(); savecopy(bestset); bestsize=cursize;
    savecopy(work);
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
      /* load work solution */
      int s=0; for(int v=0;v<V;v++) s+=work[v];
      if(s!=cursize) {}
      clearall(); for(int v=0;v<V;v++) if(work[v]) do_add(v);
      /* destroy random rectangle */
      int w=1+rndi(maxsz), h=1+rndi(maxsz);
      int x0=rndi(N), y0=rndi(N);
      for(int x=x0;x<x0+w&&x<N;x++)for(int y=y0;y<y0+h&&y<N;y++){ int v=id(x,y); if(sel[v]) do_rem(v);}
      fillgreedy();
      savecopy(work);
      if(cursize>bestsize){bestsize=cursize; savecopy(bestset); 
         fprintf(stderr,"size=%d it=%ld\n",bestsize,iters); writebest(outfn);
         continue;}
      /* if work much worse than best, reset */
      if(cursize+ (int)(rndi(6)) < bestsize){ savecopy(work); }
      if(rndi(200)==0) { clearall(); for(int v=0;v<V;v++) if(bestset[v]) do_add(v); savecopy(work); }
      iters++;
    }
    /* polish from best */
    clearall(); for(int v=0;v<V;v++) if(bestset[v]) do_add(v);
    polish(); if(cursize>bestsize){bestsize=cursize; savecopy(bestset);}
    /* also polish the work solution */
    clearall(); for(int v=0;v<V;v++) if(work[v]) do_add(v);
    polish(); if(cursize>bestsize){bestsize=cursize; savecopy(bestset);}
    fprintf(stderr,"final=%d\n",bestsize);
    writebest(outfn);
    return 0;
}
