#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static unsigned char inP[N], adjCnt[N];
static int bestWord[64], bestLen=0, bestP=0;
static unsigned char bestPath[N];
static int bestPathArr[N];
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline int id(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void build(void){
    int x,y,z;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=id(x,y,z);
        adj[v][0]=id((x+1)%NX,y,z); adj[v][1]=id((x+NX-1)%NX,y,z);
        adj[v][2]=id(x,(y+1)%NY,z); adj[v][3]=id(x,(y+NY-1)%NY,z);
        adj[v][4]=id(x,y,(z+1)%NZ); adj[v][5]=id(x,y,(z+NZ-1)%NZ);
    }
}
/* step d: 0..5 as in adj order; from v, next = adj[v][d] */
static int simWord(int *w,int p,int *outPath){
    memset(inP,0,sizeof(inP)); memset(adjCnt,0,sizeof(adjCnt));
    int cur=id(0,0,0);
    inP[cur]=1; for(int i=0;i<6;i++) adjCnt[adj[cur][i]]++;
    int L=1; if(outPath) outPath[0]=cur;
    for(long t=0;;t++){
        int d=w[t%p];
        int nx=adj[cur][d];
        if(inP[nx] || adjCnt[nx]!=1) break;
        inP[nx]=1; for(int i=0;i<6;i++) adjCnt[adj[nx][i]]++;
        cur=nx; if(outPath) outPath[L]=cur;
        L++;
        if(L>=N) break;
    }
    return L;
}
static void consider(int *w,int p){
    int L=simWord(w,p,NULL);
    if(L>bestLen){ bestLen=L; bestP=p; memcpy(bestWord,w,sizeof(int)*p);
        printf("pattern len=%d p=%d :",L,p); for(int i=0;i<p;i++) printf(" %d",w[i]); printf("\n"); fflush(stdout);
        simWord(w,p,bestPathArr);
        FILE*f=fopen("/work/pattern_best.txt","w");
        for(int i=0;i<L;i++){ int v=bestPathArr[i]; int z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);} fclose(f);
    }
}
static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }
int main(int argc,char**argv){
    build();
    double tlim = argc>1?atof(argv[1]):5.0;
    if(argc>2) rs = (unsigned long long)atoll(argv[2])*2654435761ULL+7;
    double t0=cpu();
    int w[64];
    /* exhaustive small patterns */
    for(int p=1;p<=7;p++){
        long tot=1; for(int i=0;i<p;i++) tot*=6;
        for(long code=0;code<tot;code++){
            long c=code; for(int i=0;i<p;i++){ w[i]=(int)(c%6); c/=6; }
            consider(w,p);
            if((code&1023)==0 && cpu()-t0>tlim) break;
        }
        if(cpu()-t0>tlim) break;
    }
    /* randomized longer patterns + local search */
    while(cpu()-t0<tlim){
        int p=8+rnd(25);
        for(int i=0;i<p;i++) w[i]=rnd(6);
        int L=simWord(w,p,NULL);
        /* hill climb on the word */
        for(int it=0; it<400; it++){
            int i=rnd(p), old=w[i], nv=rnd(6);
            if(nv==old) continue;
            w[i]=nv;
            int L2=simWord(w,p,NULL);
            if(L2>=L){ L=L2; if(L>bestLen) consider(w,p); }
            else w[i]=old;
        }
    }
    printf("BEST %d\n",bestLen);
    return 0;
}
