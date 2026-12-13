#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int D[3] = {NX,NY,NZ};
static int nbr[N][6];
static int ncnt[N];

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

static int buf[1024];
static int h,t;                 /* path = buf[h..t] */
static int inpath[N];
static int cnt[N];              /* number of neighbours currently in path */

static int bestpath[1024];
static int bestlen = 0;
static const char *outfile = "best.txt";

static void savebest(void){
    FILE *f = fopen(outfile,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){
        int c[3]; coords(bestpath[i],c);
        fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);
    }
    fclose(f);
}

static inline void pushback(int v){
    buf[++t]=v; inpath[v]=1;
    for(int k=0;k<6;k++) cnt[nbr[v][k]]++;
}
static inline void pushfront(int v){
    buf[--h]=v; inpath[v]=1;
    for(int k=0;k<6;k++) cnt[nbr[v][k]]++;
}
static inline void popback(void){
    int v=buf[t--]; inpath[v]=0;
    for(int k=0;k<6;k++) cnt[nbr[v][k]]--;
}
static inline void popfront(void){
    int v=buf[h++]; inpath[v]=0;
    for(int k=0;k<6;k++) cnt[nbr[v][k]]--;
}

static void clearstate(void){
    h=512; t=511;
    memset(inpath,0,sizeof inpath);
    memset(cnt,0,sizeof cnt);
}

static void reverse_path(void){
    for(int i=h,j=t;i<j;i++,j--){ int a=buf[i]; buf[i]=buf[j]; buf[j]=a; }
}

/* cost of extending end vertex `e` to candidate w: number of neighbours of w
   (other than e) that are already in the path (each of those kills an option). */
static inline int costof(int w,int e){
    int c=0;
    for(int k=0;k<6;k++){
        int u=nbr[w][k];
        if(u!=e && cnt[u]>0) c++;
    }
    return c;
}

/* gather valid extension candidates at end vertex e into out[], return count */
static inline int cands(int e,int *out,int *cst){
    int m=0;
    for(int k=0;k<6;k++){
        int w=nbr[e][k];
        if(!inpath[w] && cnt[w]==1){ cst[m]=costof(w,e); out[m]=w; m++; }
    }
    return m;
}

/* greedy extension with randomized cost-weighted choice; returns number added */
static int grow(int rand_strength){
    int added=0;
    for(;;){
        int co[6],cc[6], no, nc;
        int e0=buf[h], e1=buf[t];
        no=cands(e0,co,cc);
        /* note: for e1 == e0 (len 1) candidates identical; avoid double count */
        int cand1[6],cst1[6];
        nc=cands(e1,cand1,cst1);
        if(no==0 && nc==0) break;
        int side; /* 0 = front, 1 = back */
        if(no==0) side=1;
        else if(nc==0) side=0;
        else {
            int m0=99,m1=99;
            for(int i=0;i<no;i++) if(cc[i]<m0) m0=cc[i];
            for(int i=0;i<nc;i++) if(cst1[i]<m1) m1=cst1[i];
            if(m0<m1) side = (rnd(100) < 85) ? 0 : 1;
            else if(m1<m0) side = (rnd(100) < 85) ? 1 : 0;
            else side = rnd(2);
        }
        int *cand = side? cand1:co;
        int *cst  = side? cst1:cc;
        int m = side? nc:no;
        int mc=99;
        for(int i=0;i<m;i++) if(cst[i]<mc) mc=cst[i];
        /* softmax-ish weights */
        int wsum=0, wts[6];
        for(int i=0;i<m;i++){
            int d = cst[i]-mc;
            int wgt;
            if(rand_strength<=0) wgt = (cst[i]==mc)?1:0;
            else if(rand_strength==1) wgt = (d==0)?4:((d==1)?2:1);
            else wgt = (d==0)?8:((d==1)?4:((d==2)?2:1));
            wts[i]=wgt; wsum+=wgt;
        }
        int pick=rnd(wsum), ci=0;
        for(ci=0;ci<m-1;ci++){ if(pick<wts[ci]) break; pick-=wts[ci]; }
        int w=cand[ci];
        if(side==1) pushback(w); else pushfront(w);
        added++;
        if(t-h+1 >= 1000) break;
    }
    return added;
}

static void savecur(void){
    int len=t-h+1;
    if(len>bestlen){
        bestlen=len;
        for(int i=0;i<len;i++) bestpath[i]=buf[h+i];
        savebest();
        fprintf(stderr,"best %d\n",bestlen);
    }
}

int main(int argc,char**argv){
    double tlim = (argc>1)? atof(argv[1]) : 10.0;
    if(argc>2) rs = (uint64_t)strtoull(argv[2],0,10)*0x9E3779B97F4A7C15ULL + 12345;
    if(argc>3) outfile = argv[3];
    /* build graph */
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=idof(x,y,z), m=0;
        nbr[v][m++]=idof((x+1)%NX,y,z);
        nbr[v][m++]=idof((x+NX-1)%NX,y,z);
        nbr[v][m++]=idof(x,(y+1)%NY,z);
        nbr[v][m++]=idof(x,(y+NY-1)%NY,z);
        nbr[v][m++]=idof(x,y,(z+1)%NZ);
        nbr[v][m++]=idof(x,y,(z+NZ-1)%NZ);
        ncnt[v]=m;
    }
    clock_t start=clock();
    long iters=0;
    clearstate();
    pushback(rnd(N));
    grow(1); savecur();
    while(1){
        if(((double)(clock()-start))/CLOCKS_PER_SEC > tlim) break;
        iters++;
        /* fresh start with small probability */
        if(bestlen==0 || rnd(1000)<3){
            clearstate();
            pushback(rnd(N));
        } else {
            /* load best */
            int len=bestlen;
            clearstate();
            /* place into buffer centered */
            h = 512; t = 511;
            for(int i=0;i<len;i++) pushback(bestpath[i]);
            if(rnd(2)) reverse_path();
            /* truncate */
            int maxcut = len/2; if(maxcut<1) maxcut=1;
            int cut = 1 + rnd(maxcut);
            for(int i=0;i<cut && t>=h;i++) popback();
        }
        int rs_strength = rnd(3);
        grow(rs_strength);
        savecur();
    }
    fprintf(stderr,"iters %ld best %d\n",iters,bestlen);
    printf("%d\n",bestlen);
    return 0;
}
