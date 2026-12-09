#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define ASZ (2*NV+16)

static int nbr[NV][6];
static unsigned char inpath[NV];
static unsigned char cntv[NV];
static int a[ASZ];
static int lo, hi;
static int bestpath[NV];
static int bestlen = 0;
static unsigned long long rs;

static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }

static void initgraph(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=(x*NY+y)*NZ+z, k=0;
        int nx=(x+1)%NX, px=(x+NX-1)%NX, ny=(y+1)%NY, py=(y+NY-1)%NY, nz=(z+1)%NZ, pz=(z+NZ-1)%NZ;
        nbr[v][k++]= (nx*NY+y)*NZ+z;
        nbr[v][k++]= (px*NY+y)*NZ+z;
        nbr[v][k++]= (x*NY+ny)*NZ+z;
        nbr[v][k++]= (x*NY+py)*NZ+z;
        nbr[v][k++]= (x*NY+y)*NZ+nz;
        nbr[v][k++]= (x*NY+y)*NZ+pz;
    }
}

static inline void addv(int v){ inpath[v]=1; for(int i=0;i<6;i++) cntv[nbr[v][i]]++; }
static inline void remv(int v){ inpath[v]=0; for(int i=0;i<6;i++) cntv[nbr[v][i]]--; }
static inline int freenb(int w){ int c=0; for(int i=0;i<6;i++){ int u=nbr[w][i]; if(!inpath[u]) c++; } return c; }

/* grow path greedily from both ends */
static void grow(void){
    for(;;){
        int headv=a[hi-1], tailv=a[lo];
        int hc[6],hn=0,tc[6],tn=0;
        for(int i=0;i<6;i++){ int u=nbr[headv][i]; if(!inpath[u]&&cntv[u]==1) hc[hn++]=u; }
        for(int i=0;i<6;i++){ int u=nbr[tailv][i]; if(!inpath[u]&&cntv[u]==1) tc[tn++]=u; }
        if(hn==0&&tn==0) break;
        int athead;
        if(hn>0&&tn>0) athead=(int)(rnd()&1);
        else athead = (hn>0);
        int *c = athead?hc:tc; int n = athead?hn:tn;
        int bf=999,bi=0,ties=0;
        for(int i=0;i<n;i++){ int f=freenb(c[i]); if(f<bf){bf=f;bi=i;ties=1;} else if(f==bf){ ties++; if((int)(rnd()%(unsigned)ties)==0) bi=i; } }
        int w=c[bi];
        if(athead) a[hi++]=w; else a[--lo]=w;
        addv(w);
    }
}

static void save(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

static void setbest(void){
    int L=hi-lo;
    if(L>bestlen){
        bestlen=L;
        for(int i=0;i<L;i++) bestpath[i]=a[lo+i];
        save("best.txt");
        fprintf(stderr,"best %d\n",bestlen);
    }
}

int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if(!rs) rs=12345;
    initgraph();
    clock_t t0=clock();

    /* initial: grow from scratch from best of many random starts */
    for(;;){
        memset(inpath,0,sizeof(inpath));
        memset(cntv,0,sizeof(cntv));
        lo=NV; hi=NV;
        int s=(int)(rnd()%NV);
        a[hi++]=s; addv(s);
        grow();
        int L=hi-lo;
        if(L>bestlen){ setbest(); }
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim*0.2) break;
    }

    /* local search with kicks */
    /* restore best as current */
    memset(inpath,0,sizeof(inpath));
    memset(cntv,0,sizeof(cntv));
    lo=NV; hi=NV;
    for(int i=0;i<bestlen;i++){ a[hi++]=bestpath[i]; addv(bestpath[i]); }
    int curlen=bestlen;

    long iters=0;
    int sinceimp=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        iters++;
        int K = 1 + (int)(rnd()%6);
        if(K>curlen-2) K = curlen-2;
        if(K<1) K=1;
        int side = (int)(rnd()&1);
        int removed[8]; int nr=0;
        for(int i=0;i<K;i++){
            int v;
            if(side){ v=a[--hi]; } else { v=a[lo++]; }
            removed[nr++]=v; remv(v);
        }
        int lo0=lo, hi0=hi;
        grow();
        int newlen=hi-lo;
        int accept;
        if(newlen>=curlen) accept=1;
        else if(newlen>=curlen-2 && (int)(rnd()%1000)<20) accept=1;
        else accept=0;
        if(accept){
            curlen=newlen;
            if(newlen>bestlen){ setbest(); sinceimp=0; }
            else sinceimp++;
        } else {
            /* undo growth */
            while(hi>hi0) remv(a[--hi]);
            while(lo<lo0) remv(a[lo++]);
            /* restore removed */
            if(side){ for(int i=nr-1;i>=0;i--){ a[hi++]=removed[i]; addv(removed[i]); } }
            else { for(int i=nr-1;i>=0;i--){ a[--lo]=removed[i]; addv(removed[i]); } }
            sinceimp++;
        }
        if(sinceimp>20000){
            sinceimp=0;
            /* restart from best */
            memset(inpath,0,sizeof(inpath));
            memset(cntv,0,sizeof(cntv));
            lo=NV; hi=NV;
            for(int i=0;i<bestlen;i++){ a[hi++]=bestpath[i]; addv(bestpath[i]); }
            curlen=bestlen;
        }
    }
    fprintf(stderr,"final best %d iters %ld\n",bestlen,iters);
    save("best.txt");
    return 0;
}
