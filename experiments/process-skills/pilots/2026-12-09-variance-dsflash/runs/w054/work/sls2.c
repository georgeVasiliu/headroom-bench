#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int N,V,ntri;
static int (*tri)[3];
static int *tstart,*tadj;
static int *inS,*nsat,*wt;
static int *best; static int bestSize;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static int size,nviol;
static inline void flip(int v){
    if(!inS[v]){
        inS[v]=1;size++;
        for(int q=tstart[v];q<tstart[v+1];q++){int t=tadj[q];int o=nsat[t];nsat[t]=o+1;if(o==2)nviol++;}
    } else {
        inS[v]=0;size--;
        for(int q=tstart[v];q<tstart[v+1];q++){int t=tadj[q];int o=nsat[t];nsat[t]=o-1;if(o==3)nviol--;}
    }
}
int main(int argc,char**argv){
    N=atoi(argv[1]);
    double tlimit=atof(argv[2]);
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
    int *ord=malloc(sizeof(int)*V);
    clock_t t0=clock();
    long long flips=0,restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        restarts++;
        memset(inS,0,V*sizeof(int));memset(nsat,0,ntri*sizeof(int));
        for(int i=0;i<ntri;i++)wt[i]=1;
        size=0;nviol=0;
        for(int i=0;i<V;i++)ord[i]=i;
        for(int i=V-1;i>0;i--){int j=rnd(i+1);int tmp=ord[i];ord[i]=ord[j];ord[j]=tmp;}
        for(int i=0;i<V;i++){int v=ord[i];if(!inS[v]){int ok=1;for(int q=tstart[v];q<tstart[v+1];q++)if(nsat[tadj[q]]==2){ok=0;break;}if(ok)flip(v);}}
        if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));}
        int stall=0;
        while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
            flips++;
            if(nviol==0){
                if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));fprintf(stderr,"best %d\n",bestSize);}
                /* perturbation: add a random var minimizing conflicts */
                int bv=-1,bc=1<<30;
                for(int i=0;i<V;i++)if(!inS[i]){
                    int c=0;for(int q=tstart[i];q<tstart[i+1];q++)if(nsat[tadj[q]]==2)c++;
                    if(c<bc){bc=c;bv=i;if(c==1)break;}
                }
                if(bv<0)break;
                flip(bv);
                stall=0;
                continue;
            }
            /* pick a random violated triple */
            int t; int tries=0;
            do{t=rnd(ntri);tries++;}while(nsat[t]!=3&&tries<1000);
            if(nsat[t]!=3){ /* fallback scan */
                for(t=0;t<ntri;t++)if(nsat[t]==3)break;
            }
            /* best move among the 3 */
            int bv=-1;double bs=-1e18;
            for(int k=0;k<3;k++){int v=tri[t][k];double d;
                if(!inS[v]){d=1.0;for(int q=tstart[v];q<tstart[v+1];q++){int tt=tadj[q];if(nsat[tt]==2)d-=wt[tt];}}
                else{d=-1.0;for(int q=tstart[v];q<tstart[v+1];q++){int tt=tadj[q];if(nsat[tt]==3)d+=wt[tt];}}
                if(d>bs){bs=d;bv=v;}
            }
            if(rnd(1000)<30){bv=tri[t][rnd(3)];}
            if(bs<=0.0)wt[t]+=1;
            flip(bv);
            stall++;
            if(stall>200000){break;}
        }
    }
    fprintf(stderr,"restarts %lld flips %lld\n",restarts,flips);
    printf("%d\n",bestSize);
    for(int i=0;i<V;i++)if(best[i])printf("%d %d\n",i/N,i%N);
    return 0;
}
