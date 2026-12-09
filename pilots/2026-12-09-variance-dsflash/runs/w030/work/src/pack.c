#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define PC 7

static int piece[PC][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

typedef struct { int cells[PC]; } Pl;
static Pl *pls; static int npls;

static int orient[8][PC][2]; static int norient;

static void norm7(int cs[PC][2]){
    int mx=100,my=100,i;
    for(i=0;i<PC;i++){ if(cs[i][0]<mx)mx=cs[i][0]; if(cs[i][1]<my)my=cs[i][1]; }
    for(i=0;i<PC;i++){ cs[i][0]-=mx; cs[i][1]-=my; }
}
static int cmpc(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}
static int same(int a[PC][2],int b[PC][2]){int i;for(i=0;i<PC;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}

static void build_orients(void){
    int cur[PC][2], i, k, j, r, m;
    norient=0;
    for(i=0;i<PC;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
    for(r=0;r<4;r++){
        /* rotate */
        for(m=0;m<2;m++){
            int t[PC][2];
            for(i=0;i<PC;i++){ t[i][0]= m? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1]; }
            norm7(t); qsort(t,PC,sizeof(t[0]),cmpc);
            int found=0;
            for(k=0;k<norient;k++) if(same(t,orient[k])){found=1;break;}
            if(!found){ for(i=0;i<PC;i++){orient[norient][i][0]=t[i][0];orient[norient][i][1]=t[i][1];} norient++; }
        }
        /* rotate cur by 90: (x,y)->(y,-x) */
        int t2[PC][2];
        for(i=0;i<PC;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; }
        for(i=0;i<PC;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}
    }
}

static void build_placements(void){
    int maxp = 8*N*N;
    pls = malloc(sizeof(Pl)*maxp);
    npls=0;
    int o;
    for(o=0;o<norient;o++){
        int mx=0,my=0,i;
        for(i=0;i<PC;i++){ if(orient[o][i][0]>mx)mx=orient[o][i][0]; if(orient[o][i][1]>my)my=orient[o][i][1]; }
        int dx,dy;
        for(dy=0;dy+my<N;dy++) for(dx=0;dx+mx<N;dx++){
            for(i=0;i<PC;i++) pls[npls].cells[i]=(orient[o][i][0]+dx)*N+(orient[o][i][1]+dy);
            npls++;
        }
    }
}

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static char occ[NN];       /* placement index+1 occupying cell, 0 = free */
static int curlist[400]; static int ncur;

static int try_add(int p){
    int i; int *c=pls[p].cells;
    for(i=0;i<PC;i++) if(occ[c[i]]) return 0;
    for(i=0;i<PC;i++) occ[c[i]]=1;
    curlist[ncur++]=p;
    return 1;
}
static void rem_piece_at(int idx){ /* idx into curlist */
    int p=curlist[idx], i; int *c=pls[p].cells;
    for(i=0;i<PC;i++) occ[c[i]]=0;
    curlist[idx]=curlist[--ncur];
}

static int *perm;
static int bestlist[400]; static int nbest;
static int bestcnt;

static void save_best(void){
    if(ncur>bestcnt){ bestcnt=ncur; memcpy(bestlist,curlist,sizeof(int)*ncur);
        FILE*f=fopen("/work/best.txt","w");
        int i,j; for(i=0;i<ncur;i++){ for(j=0;j<PC;j++){ int c=pls[curlist[i]].cells[j]; fprintf(f,"%d %d ", c/N, c%N);} fprintf(f,"\n"); }
        fclose(f);
        fprintf(stderr,"best %d\n",bestcnt);
    }
}

int main(int argc,char**argv){
    build_orients(); build_placements();
    fprintf(stderr,"orients %d placements %d\n",norient,npls);
    perm=malloc(sizeof(int)*npls);
    if(argc>1) rngstate = strtoull(argv[1],0,10)*2654435761ULL+12345;
    long long iters = argc>2? atoll(argv[2]) : 1000000;
    double tlim = argc>3? atof(argv[3]) : 100.0;
    clock_t t0=clock();
    bestcnt=0;
    long long it;
    for(it=0; it<iters; it++){
        if((it&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
        /* reset */
        memset(occ,0,sizeof(occ)); ncur=0;
        int i;
        for(i=0;i<npls;i++) perm[i]=i;
        /* shuffle */
        for(i=npls-1;i>0;i--){ int j=rnd(i+1); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
        for(i=0;i<npls;i++) try_add(perm[i]);
        save_best();
        /* local search */
        int stale=0;
        while(stale<200){
            int r = 1+rnd(6);
            int base=ncur;
            int *saved=malloc(sizeof(int)*ncur); memcpy(saved,curlist,sizeof(int)*ncur);
            /* remove r random pieces */
            int q;
            for(q=0;q<r && ncur>0;q++) rem_piece_at(rnd(ncur));
            /* greedy refill */
            for(i=0;i<npls;i++){ int j=rnd(npls); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
            for(i=0;i<npls;i++) try_add(perm[i]);
            if(ncur>=base){ free(saved); if(ncur>base) stale=0; else stale++; }
            else { /* revert */
                memset(occ,0,sizeof(occ)); ncur=0;
                for(i=0;i<base;i++){ curlist[ncur++]=saved[i]; int p=saved[i],k; for(k=0;k<PC;k++) occ[pls[p].cells[k]]=1; }
                free(saved); stale++;
            }
            save_best();
        }
    }
    fprintf(stderr,"final best %d\n",bestcnt);
    return 0;
}
