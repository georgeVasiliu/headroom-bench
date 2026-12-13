#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NMAX 23
static int N;
static int V,ntri;
static int (*tri)[3];
static int *tstart,*tadj;
static int *inS,*nsat,*wt;
static int *best; static int bestSize;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

int main(int argc,char**argv){
    N=atoi(argv[1]);
    double tlimit=argc>2?atof(argv[2]):10.0;
    rngs^=(unsigned long long)(argc>3?atoi(argv[3]):1)*2654435761ULL;
    V=N*N;
    int maxT=4*N*N*N*N+100;
    tri=malloc(sizeof(int)*3*maxT);
    ntri=0;
    for(int ex=-N+1;ex<N;ex++)for(int ey=-N+1;ey<N;ey++){
        if(!ex&&!ey)continue;
        for(int tx=0;tx<N;tx++)for(int ty=0;ty<N;ty++){
            int bx=tx+ex,by=ty+ey,cx=tx+3*ex,cy=ty+3*ey;
            if(bx<0||bx>=N||by<0||by>=N||cx<0||cx>=N||cy<0||cy>=N)continue;
            tri[ntri][0]=tx*N+ty;tri[ntri][1]=bx*N+by;tri[ntri][2]=cx*N+cy;ntri++;
        }
    }
    int *deg=calloc(V+1,sizeof(int));
    for(int i=0;i<ntri;i++)for(int k=0;k<3;k++)deg[tri[i][k]]++;
    tstart=malloc((V+1)*sizeof(int));tstart[0]=0;
    for(int i=0;i<V;i++)tstart[i+1]=tstart[i]+deg[i];
    tadj=malloc(sizeof(int)*tstart[V]);
    int *pos=malloc((V+1)*sizeof(int));memcpy(pos,tstart,(V+1)*sizeof(int));
    for(int i=0;i<ntri;i++)for(int k=0;k<3;k++){int v=tri[i][k];tadj[pos[v]++]=i;}
    inS=calloc(V,sizeof(int));nsat=calloc(ntri,sizeof(int));wt=malloc(sizeof(int)*ntri);
    best=calloc(V,sizeof(int));
    int *viol=malloc(sizeof(int)*ntri);
    clock_t t0=clock();
    int restart=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        restart++;
        memset(inS,0,V*sizeof(int));memset(nsat,0,ntri*sizeof(int));
        for(int i=0;i<ntri;i++)wt[i]=1;
        long long size=0,pen=0;
        /* start: random greedy */
        int *ord=malloc(V*sizeof(int));
        for(int i=0;i<V;i++)ord[i]=i;
        for(int i=V-1;i>0;i--){int j=rnd(i+1);int tmp=ord[i];ord[i]=ord[j];ord[j]=tmp;}
        /* greedy: use nsat to check */
        for(int i=0;i<V;i++){int v=ord[i];int ok=1;
            for(int q=tstart[v];q<tstart[v+1];q++)if(nsat[tadj[q]]==2){ok=0;break;}
            if(ok){inS[v]=1;size++;for(int q=tstart[v];q<tstart[v+1];q++)nsat[tadj[q]]++;}
        }
        if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));}
        long long steps=0;
        while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
            steps++;
            /* collect violated */
            int nv=0;
            for(int i=0;i<ntri;i++)if(nsat[i]==3)viol[nv++]=i;
            if(nv==0){
                /* free add: pick random var with no conflict */
                int c=0;
                for(int i=0;i<V;i++)if(!inS[i]){int ok=1;for(int q=tstart[i];q<tstart[i+1];q++)if(nsat[tadj[q]]==2){ok=0;break;} if(ok)ord[c++]=i;}
                if(c==0){ /* local optimum feasible */
                    if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));}
                    break;
                }
                int v=ord[rnd(c)];
                inS[v]=1;size++;for(int q=tstart[v];q<tstart[v+1];q++)nsat[tadj[q]]++;
                if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));}
                continue;
            }
            int t=viol[rnd(nv)];
            /* choose best var in t: score = delta objective = (x? -1:+1) - (penalty change) */
            int bv=-1; double bs=-1e18;
            for(int k=0;k<3;k++){
                int v=tri[t][k];
                double d;
                if(!inS[v]){ /* 0->1: size+1, penalty increases by wt[t] plus other triples becoming violated */
                    d=1.0;
                    for(int q=tstart[v];q<tstart[v+1];q++){int tt=tadj[q];if(nsat[tt]==2)d-=wt[tt];}
                } else {
                    d=-1.0;
                    for(int q=tstart[v];q<tstart[v+1];q++){int tt=tadj[q];if(nsat[tt]==3)d+=wt[tt];}
                }
                if(d>bs){bs=d;bv=v;}
            }
            /* noise */
            if(rnd(100)<5){ int k=rnd(3); bv=tri[t][k]; }
            if(bs<0.5 && bs>-1e17){ wt[t]+=1; }
            int v=bv;
            if(!inS[v]){inS[v]=1;size++;for(int q=tstart[v];q<tstart[v+1];q++)nsat[tadj[q]]++;}
            else{inS[v]=0;size--;for(int q=tstart[v];q<tstart[v+1];q++)nsat[tadj[q]]--;}
            /* check feasible & record */
            int violcount=0;
            for(int i=0;i<ntri&&violcount==0;i++)if(nsat[i]==3)violcount=1;
            if(!violcount&&size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));}
        }
        free(ord);
    }
    fprintf(stderr,"restarts %d\n",restart);
    printf("%d\n",bestSize);
    for(int i=0;i<V;i++)if(best[i])printf("%d %d\n",i/N,i%N);
    return 0;
}
