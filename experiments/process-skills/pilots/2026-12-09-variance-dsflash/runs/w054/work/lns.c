#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int N,V,ntri;
static int (*tri)[3];
static int *tstart,*tadj;
static int *inS,*cnt;
static int *best; static int bestSize;
static int size;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

/* line machinery */
static int lpos[1024];
static int fbd[32];
static int *conlist[32]; static int conN[32], conCap[32];
static int curmask[32];
static int bestVal; static int bestMask;
static int seedline[32];
static int L;

static inline void addPoint(int v){
    inS[v]=1;size++;
    for(int q=tstart[v];q<tstart[v+1];q++)cnt[tadj[q]]++;
}
static inline void remPoint(int v){
    inS[v]=0;size--;
    for(int q=tstart[v];q<tstart[v+1];q++)cnt[tadj[q]]--;
}

static void dfs(int i,int mask,int cur){
    if(i==L){ if(cur>bestVal){bestVal=cur;bestMask=mask;} return; }
    if(cur+(L-i)<=bestVal) return;
    if(!fbd[i]){
        int ok=1;
        for(int q=0;q<conN[i];q++) if((mask&conlist[i][q])==conlist[i][q]){ok=0;break;}
        if(ok){
            if(xr()&1){ dfs(i+1,mask|(1<<i),cur+1); dfs(i+1,mask,cur); }
            else { dfs(i+1,mask,cur); dfs(i+1,mask|(1<<i),cur+1); }
            return;
        }
    }
    dfs(i+1,mask,cur);
}

static int seen[40000]; static int stamp=0;

/* lines storage */
static int nlines; static int *lstart; static int *lmem;

static int optimizeLine(int li){
    int s=lstart[li], e=lstart[li+1];
    L=e-s;
    for(int i=0;i<L;i++){ lpos[lmem[s+i]]=i; }
    for(int i=0;i<L;i++){ fbd[i]=0; conN[i]=0; }
    stamp++;
    for(int i=0;i<L;i++){
        int v=lmem[s+i];
        for(int q=tstart[v];q<tstart[v+1];q++){
            int t=tadj[q];
            if(seen[t]==stamp) continue;
            seen[t]=stamp;
            int k=0,b=cnt[t], p[3];
            for(int j=0;j<3;j++){ int w=tri[t][j]; int pp=lpos[w];
                if(pp>=0){ p[k++]=pp; if(inS[w]) b--; }
            }
            if(b+k<3) continue;
            int lim=2-b; /* max chosen among these k positions */
            if(lim>=k) continue;
            if(lim==0){ for(int j=0;j<k;j++) fbd[p[j]]=1; }
            else if(lim==1){
                for(int a=0;a<k;a++)for(int c=a+1;c<k;c++){
                    int hi=p[a]>p[c]?p[a]:p[c], lo=p[a]>p[c]?p[c]:p[a];
                    int m=1<<lo;
                    /* append to conlist[hi] */
                    if(conN[hi]==conCap[hi]){ conCap[hi]=conCap[hi]?conCap[hi]*2:4; conlist[hi]=realloc(conlist[hi],conCap[hi]*sizeof(int)); }
                    conlist[hi][conN[hi]++]=m;
                }
            } else { /* lim==2, k==3 */
                int a=p[0],b2=p[1],c2=p[2];
                int hi=a,lo1=b2,lo2=c2;
                if(b2>hi){lo2=lo1;lo1=hi;hi=b2;} else {lo2=b2;lo1=a;hi=c2;}
                /* recompute cleanly */
                int arr[3]={p[0],p[1],p[2]};
                for(int x=0;x<3;x++)for(int y=x+1;y<3;y++)if(arr[y]<arr[x]){int tmp=arr[x];arr[x]=arr[y];arr[y]=tmp;}
                hi=arr[2]; int m=(1<<arr[0])|(1<<arr[1]);
                if(conN[hi]==conCap[hi]){ conCap[hi]=conCap[hi]?conCap[hi]*2:4; conlist[hi]=realloc(conlist[hi],conCap[hi]*sizeof(int)); }
                conlist[hi][conN[hi]++]=m;
                (void)a;(void)b2;(void)c2;(void)lo1;(void)lo2;
            }
        }
    }
    bestVal=-1; bestMask=0;
    dfs(0,0,0);
    for(int i=0;i<L;i++) lpos[lmem[s+i]]=-1;
    /* apply */
    int oldc=0,newc=0;
    for(int i=0;i<L;i++){ if(inS[lmem[s+i]]) oldc++; if(bestMask>>i&1) newc++; }
    if(newc<=oldc) return 0;
    for(int i=0;i<L;i++){ int v=lmem[s+i]; int want=(bestMask>>i)&1; if(want&&!inS[v]) addPoint(v); else if(!want&&inS[v]) remPoint(v); }
    return 1;
}

int main(int argc,char**argv){
    N=23; V=N*N;
    double tlimit=argc>1?atof(argv[1]):10.0;
    rngs^=(unsigned long long)(argc>2?atoi(argv[2]):1)*2654435761ULL;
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
    inS=calloc(V,sizeof(int));cnt=calloc(ntri,sizeof(int));
    best=calloc(V,sizeof(int));
    for(int i=0;i<V;i++)lpos[i]=-1;
    for(int i=0;i<32;i++){conlist[i]=NULL;conN[i]=0;conCap[i]=0;}
    memset(seen,0,sizeof(seen));

    /* build lines: directions */
    int dirs[][2]={{1,0},{0,1},{1,1},{1,-1},{2,1},{1,2},{2,-1},{1,-2},{3,1},{1,3},{3,-1},{1,-3}};
    int nd=12;
    int cap=200000; lstart=malloc(sizeof(int)*cap); lmem=malloc(sizeof(int)*cap*4);
    nlines=0; int lmemN=0;
    lstart[0]=0;
    for(int d=0;d<nd;d++){
        int dx=dirs[d][0],dy=dirs[d][1];
        for(int x=0;x<N;x++)for(int y=0;y<N;y++){
            int px=x-dx,py=y-dy;
            if(px>=0&&px<N&&py>=0&&py<N) continue;
            int cx=x,cy=y; int len=0;
            int tmpst=lmemN;
            while(cx>=0&&cx<N&&cy>=0&&cy<N){ lmem[lmemN++]=cx*N+cy; cx+=dx; cy+=dy; len++; }
            if(len>=3){ lstart[++nlines]=lmemN; } else { lmemN=tmpst; }
        }
    }
    fprintf(stderr,"lines %d\n",nlines);

    /* initial: greedy random */
    int *ord=malloc(sizeof(int)*V);
    for(int i=0;i<V;i++)ord[i]=i;
    for(int i=V-1;i>0;i--){int j=rnd(i+1);int tmp=ord[i];ord[i]=ord[j];ord[j]=tmp;}
    for(int i=0;i<V;i++){int v=ord[i];if(!inS[v]){int ok=1;for(int q=tstart[v];q<tstart[v+1];q++)if(cnt[tadj[q]]==2){ok=0;break;}if(ok)addPoint(v);}}
    /* warm start from file if given */
    if(argc>3){
        size=0; memset(inS,0,V*sizeof(int)); memset(cnt,0,ntri*sizeof(int));
        FILE*f=fopen(argv[3],"r"); char line[64];
        if(f){ while(fgets(line,64,f)){ int a,b; if(sscanf(line,"%d %d",&a,&b)==2){ int v=a*N+b; if(!inS[v]){int ok=1;for(int q=tstart[v];q<tstart[v+1];q++)if(cnt[tadj[q]]==2){ok=0;break;} if(ok)addPoint(v);}} } fclose(f); }
    }
    bestSize=size; memcpy(best,inS,V*sizeof(int));
    fprintf(stderr,"init %d\n",size);
    clock_t t0=clock();
    long long sweeps=0;
    int stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        sweeps++;
        int improved=0;
        int off=rnd(nlines);
        for(int q=0;q<nlines;q++){
            int li=(q+off)%nlines;
            if(optimizeLine(li)) improved=1;
            if(((q&63)==0)&&(double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
        }
        if(size>bestSize){bestSize=size;memcpy(best,inS,V*sizeof(int));fprintf(stderr,"best %d sweep %lld\n",bestSize,sweeps);}
        if(!improved){
            stall++;
            /* kick: clear a random line */
            int li=rnd(nlines);
            for(int i=lstart[li];i<lstart[li+1];i++) if(inS[lmem[i]]) remPoint(lmem[i]);
            if(stall>60){ /* restore best */
                memcpy(inS,best,V*sizeof(int)); size=0; memset(cnt,0,ntri*sizeof(int));
                for(int v=0;v<V;v++) if(inS[v]){ size++; for(int q=tstart[v];q<tstart[v+1];q++) cnt[tadj[q]]++; }
                stall=0;
            }
        } else stall=0;
    }
    fprintf(stderr,"sweeps %lld\n",sweeps);
    printf("%d\n",bestSize);
    for(int i=0;i<V;i++)if(best[i])printf("%d %d\n",i/N,i%N);
    return 0;
}
