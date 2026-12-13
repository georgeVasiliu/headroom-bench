#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
static int P,Q;
static uint64_t lnb[N][2];   /* for line j: bitset over points 0..P-1 */
static uint64_t pl[N][2];    /* for point i: bitset over line-index 0..Q-1 */
static uint64_t coP[N][2];   /* for point i: points sharing a line with i (excl i) */
static int eu[4000],ev[4000],m;

static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline int tb(uint64_t*a,int b){ return (a[b>>6]>>(b&63))&1; }

static int bestm=0; static int beu[4000],bev[4000];
static const char*outfile;
static void savebest(void){
    if(m<=bestm) return; bestm=m;
    memcpy(beu,eu,sizeof(int)*m); memcpy(bev,ev,sizeof(int)*m);
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<m;i++) fprintf(f,"%d %d\n",beu[i]<bev[i]?beu[i]:bev[i], beu[i]<bev[i]?bev[i]:beu[i]);
    fclose(f);
}
static void recompute_coP(void){
    for(int a=0;a<P;a++){
        uint64_t r0=0,r1=0;
        for(int w=0;w<2;w++){ uint64_t x=pl[a][w]; while(x){ int b=w*64+__builtin_ctzll(x); x&=x-1; r0|=lnb[b][0]; r1|=lnb[b][1]; } }
        if(a<64) r0&=~(1ULL<<a); else r1&=~(1ULL<<(a-64));
        coP[a][0]=r0; coP[a][1]=r1;
    }
}
static int valid(int i,int j){
    if(tb(lnb[j],i)) return 0;
    if((coP[i][0]&lnb[j][0])||(coP[i][1]&lnb[j][1])) return 0;
    return 1;
}
static void addE(int i,int j){
    uint64_t a0=lnb[j][0],a1=lnb[j][1];
    for(int w=0;w<2;w++){ uint64_t x=w?a1:a0; while(x){ int ip=w*64+__builtin_ctzll(x); x&=x-1;
        if(ip<64){ coP[ip][0]|=1ULL<<i; } else { coP[ip][1]|=1ULL<<(i-64);} 
        if(i<64){ coP[i][0]|=1ULL<<ip; } else { coP[i][1]|=1ULL<<(ip-64);} } }
    if(i<64) lnb[j][0]|=1ULL<<i; else lnb[j][1]|=1ULL<<(i-64);
    pl[i][j>>6]|=1ULL<<(j&63);
    eu[m]=i; ev[m]=P+j; m++;
}
static void delI(int idx){
    int i=eu[idx], j=ev[idx]-P;
    if(i<64) lnb[j][0]&=~(1ULL<<i); else lnb[j][1]&=~(1ULL<<(i-64));
    pl[i][j>>6]&=~(1ULL<<(j&63));
    m--; eu[idx]=eu[m]; ev[idx]=ev[m];
}
static int ord[N*N][2],nord;
static void greedy_fill(int passes){
    for(int p=0;p<passes;p++){
        int added=0;
        for(int i=nord-1;i>0;i--){ int j=rnd(i+1); int a=ord[i][0],b=ord[i][1]; ord[i][0]=ord[j][0]; ord[i][1]=ord[j][1]; ord[j][0]=a; ord[j][1]=b; }
        for(int t=0;t<nord;t++){ int i=ord[t][0], j=ord[t][1]; if(valid(i,j)){ addE(i,j); added++; } }
        savebest(); if(!added) break;
    }
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    outfile = argc>2?argv[2]:"bbest.txt";
    if(argc>3) rngstate=strtoull(argv[3],0,10)|1;
    clock_t t0=clock();
    int plo=argc>4?atoi(argv[4]):34, phi=argc>5?atoi(argv[5]):44;
    for(P=plo;P<=phi;P++){
      Q=N-P;
      nord=0; for(int i=0;i<P;i++) for(int j=0;j<Q;j++){ ord[nord][0]=i; ord[nord][1]=j; nord++; }
      while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>=tlim) break;
        memset(lnb,0,sizeof(lnb)); memset(pl,0,sizeof(pl)); memset(coP,0,sizeof(coP)); m=0;
        greedy_fill(6);
        int guard=0;
        while(1){
            if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlim) break;
            int k=1+rnd(4); if(k>m)k=m;
            for(int t=0;t<k;t++) delI(rnd(m));
            recompute_coP();
            greedy_fill(4);
            if(m<bestm-8){ guard++; if(guard>0) break; }
        }
      }
      fprintf(stderr,"P=%d done, best=%d\n",P,bestm);
      if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlim) break;
    }
    fprintf(stderr,"BEST %d\n",bestm);
    return 0;
}
