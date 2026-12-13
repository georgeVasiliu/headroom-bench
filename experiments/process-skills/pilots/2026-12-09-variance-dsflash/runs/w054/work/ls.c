#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 23
#define V (N*N)
#define MAXT 40000

static int tri[MAXT][3];
static int ntri=0;
static int *tstart, *tadj;   /* CSR: for vertex, list of triple ids */
static int inS[V], cnt[MAXT], ext[V], curSize;
static int bestSize=0, best[V];
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()% (unsigned)n);}

static inline int third(int t,int a,int b){int x=tri[t][0],y=tri[t][1],z=tri[t][2];if(x!=a&&x!=b)return x;if(y!=a&&y!=b)return y;return z;}

static void addv(int v){
    inS[v]=1;curSize++;
    for(int i=tstart[v];i<tstart[v+1];i++){int t=tadj[i];cnt[t]++;
        if(cnt[t]==2){int u=tri[t][0];if(inS[u])u=tri[t][1];if(inS[u])u=tri[t][2];ext[u]++;}
    }
}
static void remv(int v){
    inS[v]=0;curSize--;
    for(int i=tstart[v];i<tstart[v+1];i++){int t=tadj[i];
        if(cnt[t]==2){int u=tri[t][0];if(inS[u]||u==v)u=tri[t][1];if((inS[u]||u==v)&&u!=tri[t][0])u=tri[t][2];ext[u]--;}
        cnt[t]--;
    }
}
/* safer remv: find not-in-S vertex before removal among triple, excluding v */
static void remv2(int v){
    inS[v]=0;curSize--;
    for(int i=tstart[v];i<tstart[v+1];i++){int t=tadj[i];
        if(cnt[t]==2){
            int u=-1;
            for(int k=0;k<3;k++){int w=tri[t][k]; if(w!=v && !inS[w]) u=w;}
            ext[u]--;
        }
        cnt[t]--;
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):10.0;
    rngs ^= (unsigned long long)(argc>2?atoi(argv[2]):1)*2654435761ULL;
    /* generate triples */
    for(int ex=-N+1;ex<N;ex++)for(int ey=-N+1;ey<N;ey++){
        if(!ex&&!ey)continue;
        for(int tx=0;tx<N;tx++)for(int ty=0;ty<N;ty++){
            int bx=tx+ex,by=ty+ey,cx=tx+3*ex,cy=ty+3*ey;
            if(bx<0||bx>=N||by<0||by>=N||cx<0||cx>=N||cy<0||cy>=N)continue;
            int a=tx*N+ty,b=bx*N+by,c=cx*N+cy;
            tri[ntri][0]=a;tri[ntri][1]=b;tri[ntri][2]=c;ntri++;
        }
    }
    fprintf(stderr,"triples %d\n",ntri);
    int *deg=calloc(V+1,sizeof(int));
    for(int i=0;i<ntri;i++)for(int k=0;k<3;k++)deg[tri[i][k]]++;
    tstart=malloc((V+1)*sizeof(int));tstart[0]=0;
    for(int i=0;i<V;i++)tstart[i+1]=tstart[i]+deg[i];
    tadj=malloc(tstart[V]*sizeof(int));
    int *pos=malloc((V+1)*sizeof(int));memcpy(pos,tstart,(V+1)*sizeof(int));
    for(int i=0;i<ntri;i++)for(int k=0;k<3;k++){int v=tri[i][k];tadj[pos[v]++]=i;}
    int *order=malloc(V*sizeof(int));
    clock_t t0=clock();
    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        /* restart: random greedy */
        memset(inS,0,sizeof(int)*V);memset(cnt,0,sizeof(int)*ntri);memset(ext,0,sizeof(int)*V);curSize=0;
        for(int i=0;i<V;i++)order[i]=i;
        for(int i=V-1;i>0;i--){int j=rnd(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
        for(int i=0;i<V;i++){int v=order[i];if(!inS[v]&&ext[v]==0)addv(v);}
        /* local search */
        for(int step=0;step<200000;step++){
            iters++;
            /* free additions */
            int added=1;
            while(added){
                added=0;
                int c=0;
                for(int i=0;i<V;i++)if(!inS[i]&&ext[i]==0)order[c++]=i;
                if(c){addv(order[rnd(c)]);added=1;if(curSize>bestSize){bestSize=curSize;memcpy(best,inS,sizeof(int)*V);}}
            }
            /* pick v not in S with minimal ext, random tie-break */
            int m=1<<30,nc=0;
            for(int i=0;i<V;i++)if(!inS[i]){if(ext[i]<m){m=ext[i];nc=1;order[0]=i;}else if(ext[i]==m){order[nc++]=i;}}
            int v=order[rnd(nc)];
            /* remove all conflicting vertices (those in S sharing a triple with cnt==2 with v) */
            int rem[64],nr=0;
            for(int i=tstart[v];i<tstart[v+1];i++){int t=tadj[i];if(cnt[t]==2){
                for(int k=0;k<3;k++){int w=tri[t][k];if(w!=v&&inS[w]){int dup=0;for(int q=0;q<nr;q++)if(rem[q]==w)dup=1;if(!dup)rem[nr++]=w;}}
            }}
            for(int q=0;q<nr;q++)remv2(rem[q]);
            addv(v);
            if(curSize>bestSize){bestSize=curSize;memcpy(best,inS,sizeof(int)*V);}
        }
    }
    fprintf(stderr,"iters %lld\n",iters);
    printf("%d\n",bestSize);
    for(int i=0;i<V;i++)if(best[i])printf("%d %d\n",i/N,i%N);
    return 0;
}
