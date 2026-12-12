#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define CAP 600

static int nbr[N][6];

static uint64_t rs = 0x123456789abcdefULL;
static inline uint64_t rnd64(void){
    rs += 0x9E3779B97F4A7C15ULL;
    uint64_t z = rs;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline int rnd(int n){ return (int)(rnd64() % (uint64_t)n); }

static int idof(int x,int y,int z){ return (x*NY + y)*NZ + z; }
static void coords(int v,int*c){ c[2]=v%NZ; int t=v/NZ; c[1]=t%NY; c[0]=t/NY; }

static int buf[CAP+300];
static int h,t;
static int inpath[N];
static int cnt[N];

static int bestpath[CAP];
static int bestlen=0;
static const char *outfile="best2.txt";

static void savebest(void){
    FILE *f=fopen(outfile,"w"); if(!f) return;
    for(int i=0;i<bestlen;i++){int c[3];coords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
    fclose(f);
}
static inline void pushback(int v){ buf[++t]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void pushfront(int v){ buf[--h]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void popback(void){ int v=buf[t--]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }
static inline void popfront(void){ int v=buf[h++]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }
static void clearstate(void){ h=256; t=255; memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt); }

static inline int costof(int w,int e){
    int c=0;
    for(int k=0;k<6;k++){ int u=nbr[w][k]; if(u!=e && cnt[u]>0) c++; }
    return c;
}
static inline int cands(int e,int *out,int *cst){
    int m=0;
    for(int k=0;k<6;k++){ int w=nbr[e][k]; if(!inpath[w] && cnt[w]==1){ cst[m]=costof(w,e); out[m]=w; m++; } }
    return m;
}

static int grow(int strength){
    int added=0;
    for(;;){
        int co[6],cc[6],c1[6],s1[6];
        int no=cands(buf[h],co,cc);
        int nc=cands(buf[t],c1,s1);
        if(no==0&&nc==0) break;
        int side;
        if(no==0) side=1; else if(nc==0) side=0;
        else{
            int m0=99,m1=99;
            for(int i=0;i<no;i++) if(cc[i]<m0) m0=cc[i];
            for(int i=0;i<nc;i++) if(s1[i]<m1) m1=s1[i];
            if(m0<m1) side=(rnd(100)<85)?0:1;
            else if(m1<m0) side=(rnd(100)<85)?1:0;
            else side=rnd(2);
        }
        int *cand=side?c1:co, *cst=side?s1:cc; int m=side?nc:no;
        int mc=99; for(int i=0;i<m;i++) if(cst[i]<mc) mc=cst[i];
        int wts[6],wsum=0;
        for(int i=0;i<m;i++){
            int d=cst[i]-mc,wgt;
            if(strength<=0) wgt=(d==0)?1:0;
            else if(strength==1) wgt=(d==0)?4:((d==1)?2:1);
            else wgt=(d==0)?8:((d==1)?4:((d==2)?2:1));
            wts[i]=wgt; wsum+=wgt;
        }
        int pick=rnd(wsum),ci=0;
        for(ci=0;ci<m-1;ci++){ if(pick<wts[ci]) break; pick-=wts[ci]; }
        if(side==1) pushback(cand[ci]); else pushfront(cand[ci]);
        added++;
    }
    return added;
}

static void savecur(void){
    int len=t-h+1;
    if(len>bestlen){ bestlen=len; for(int i=0;i<len;i++) bestpath[i]=buf[h+i]; savebest(); }
}

/* current accepted solution */
static int cur[CAP]; static int curlen=0;

int main(int argc,char**argv){
    double tlim=(argc>1)?atof(argv[1]):10.0;
    if(argc>2) rs=(uint64_t)strtoull(argv[2],0,10)*0x9E3779B97F4A7C15ULL+12345;
    if(argc>3) outfile=argv[3];
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=idof(x,y,z),m=0;
        nbr[v][m++]=idof((x+1)%NX,y,z); nbr[v][m++]=idof((x+NX-1)%NX,y,z);
        nbr[v][m++]=idof(x,(y+1)%NY,z); nbr[v][m++]=idof(x,(y+NY-1)%NY,z);
        nbr[v][m++]=idof(x,y,(z+1)%NZ); nbr[v][m++]=idof(x,y,(z+NZ-1)%NZ);
    }
    clock_t start=clock();
    long iters=0, sinceimp=0;
    /* initial */
    clearstate(); pushback(rnd(N)); grow(1); savecur();
    curlen=t-h+1; memcpy(cur,buf+h,sizeof(int)*curlen);
    while(1){
        if(((double)(clock()-start))/CLOCKS_PER_SEC>tlim) break;
        iters++;
        /* restore cur */
        clearstate();
        for(int i=0;i<curlen;i++) pushback(cur[i]);
        /* choose destroy size */
        int r=rnd(100);
        int cut;
        if(r<50) cut=1+rnd(3);
        else if(r<85) cut=1+rnd(curlen/3+1);
        else cut=1+rnd(curlen/2+1);
        if(cut>=curlen) cut=curlen-1;

        /* reverse sometimes to cut the other end */
        int rev = rnd(2);
        if(rev){ for(int i=h,j=t;i<j;i++,j--){int a=buf[i];buf[i]=buf[j];buf[j]=a;} }
        for(int i=0;i<cut&&t>h;i++) popback();
        grow(rnd(3));
        int len=t-h+1;
        if(len>=curlen){
            int better = len>curlen;
            curlen=len; memcpy(cur,buf+h,sizeof(int)*len);
            savecur();
            if(better) sinceimp=0;
        }
        sinceimp++;
        if(sinceimp>300000){ /* diversify: restart from best */
            if(bestlen>0){ clearstate(); for(int i=0;i<bestlen;i++) pushback(bestpath[i]); curlen=bestlen; memcpy(cur,bestpath,sizeof(int)*bestlen); }
            sinceimp=0;
        }
        if(iters%5000000==0){
            fprintf(stderr,"it %ld best %d cur %d\n",iters,bestlen,curlen);
        }
    }
    fprintf(stderr,"iters %ld best %d\n",iters,bestlen);
    printf("%d\n",bestlen);
    return 0;
}
