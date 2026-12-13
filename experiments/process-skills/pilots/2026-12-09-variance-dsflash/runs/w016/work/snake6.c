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
static int posv[NV];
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

static double tlim; static clock_t t0;
static void setbest(void){
    int L=hi-lo;
    if(L>bestlen){
        bestlen=L;
        for(int i=0;i<L;i++) bestpath[i]=a[lo+i];
        save("best.txt");
        fprintf(stderr,"best %d t=%.2f\n",bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
}

/* insert vertices that have exactly two path neighbours which are consecutive */
static int insk[128]; static int insv[128];
static int polish(void){
    int nins=0;
    for(;;){
        int found=-1, fk=-1;
        for(int i=lo;i<hi;i++) posv[a[i]]=i;
        for(int w=0;w<NV;w++){
            if(inpath[w]||cntv[w]!=2) continue;
            int p1=-1,p2=-1;
            for(int t=0;t<6;t++){ int u=nbr[w][t]; if(inpath[u]){ if(p1<0) p1=posv[u]; else p2=posv[u]; } }
            if(p1>=0&&p2>=0&&(p1-p2==1||p2-p1==1)){ found=w; fk=(p1<p2?p1:p2); break; }
        }
        if(found<0) break;
        memmove(&a[fk+2],&a[fk+1],(size_t)(hi-(fk+1))*sizeof(int));
        a[fk+1]=found; hi++; addv(found);
        if(nins<128){ insk[nins]=fk+1; insv[nins]=found; nins++; }
    }
    return nins;
}
static void unpolish(int nins){
    for(int t=nins-1;t>=0;t--){
        int k=insk[t], w=insv[t];
        remv(w);
        memmove(&a[k],&a[k+1],(size_t)(hi-(k+1))*sizeof(int));
        hi--;
    }
}

static int SB=0;
static int SBdir(int u,int v){ for(int k=0;k<3;k++)for(int t=0;t<2;t++) if(nbr[v][2*k+t]==u) return 2*k+t; return -1; }
static long nodesleft;
static long long totalnodes=0;
static int heur=0;

static void dfs(void){
    if(nodesleft<=0) return;
    nodesleft--; totalnodes++;
    int L=hi-lo;
    if(L>bestlen) setbest();
    int headv=a[hi-1], tailv=a[lo];
    int cv[12], ch[12], cs[12], n=0;
    for(int i=0;i<6;i++){ int u=nbr[headv][i]; if(!inpath[u]&&cntv[u]==1){ cv[n]=u; ch[n]=1; cs[n]=freenb(u)*8+(int)(rnd()%8); n++; } }
    for(int i=0;i<6;i++){ int u=nbr[tailv][i]; if(!inpath[u]&&cntv[u]==1){ cv[n]=u; ch[n]=0; cs[n]=freenb(u)*8+(int)(rnd()%8); n++; } }
    if(n==0){
        if(L>=bestlen-2){
            int nins=polish();
            if(hi-lo>bestlen) setbest();
            unpolish(nins);
        }
        return;
    }
    if(SB){ int hd=-1,td=-1; if(hi-lo>=2){ hd=SBdir(a[hi-1],a[hi-2]); td=SBdir(a[lo],a[lo+1]); }
      for(int i=0;i<n;i++){ int d=ch[i]?SBdir(cv[i],a[hi-1]):SBdir(cv[i],a[lo]); if(d>=0&&d==(ch[i]?hd:td)) cs[i]-=1000; } }
    for(int i=1;i<n;i++){
        int v=cv[i],h=ch[i],s=cs[i],j=i-1;
        while(j>=0 && cs[j]>s){ cv[j+1]=cv[j]; ch[j+1]=ch[j]; cs[j+1]=cs[j]; j--; }
        cv[j+1]=v; ch[j+1]=h; cs[j+1]=s;
    }
    for(int i=0;i<n;i++){
        int w=cv[i];
        if(ch[i]) a[hi++]=w; else a[--lo]=w;
        addv(w);
        dfs();
        remv(w);
        if(ch[i]) hi--; else lo++;
        if(nodesleft<=0) return;
    }
}

static void setprefix(int t){
    memset(inpath,0,sizeof(inpath));
    memset(cntv,0,sizeof(cntv));
    lo=NV; hi=NV;
    for(int i=0;i<t;i++){ a[hi++]=bestpath[i]; addv(bestpath[i]); }
}

int main(int argc,char**argv){
    tlim = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    long budget = argc>3? atol(argv[3]) : 5000;
    int fresh = argc>4? atoi(argv[4]) : 5;
    SB = argc>5? atoi(argv[5]) : 0;
    if(!rs) rs=12345;
    initgraph();
    t0=clock();
    while(bestlen<1){
        memset(inpath,0,sizeof(inpath)); memset(cntv,0,sizeof(cntv));
        lo=NV; hi=NV;
        int s=(int)(rnd()%NV); a[hi++]=s; addv(s);
        nodesleft=budget; dfs();
    }
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        iters++;
        int r=(int)(rnd()%100);
        if(r<fresh){
            memset(inpath,0,sizeof(inpath)); memset(cntv,0,sizeof(cntv));
            lo=NV; hi=NV;
            int s=(int)(rnd()%NV); a[hi++]=s; addv(s);
            nodesleft=budget; dfs();
        } else if(r<fresh+10){
            /* shake: drop a random tail chunk, then DFS */
            int L=bestlen;
            int span=L/4+1;
            int t=L-(int)(rnd()%(unsigned)span);
            if(t<1)t=1;
            setprefix(t);
            nodesleft=budget; dfs();
        } else {
            int L=bestlen;
            int span=L/2; if(span<5) span=5;
            int t=L-1-(int)(rnd()%(unsigned)span);
            if(t<1)t=1;
            setprefix(t);
            nodesleft=budget; dfs();
        }
    }
    fprintf(stderr,"final best %d iters %ld nodes %lld\n",bestlen,iters,totalnodes);
    save("best.txt");
    return 0;
}
