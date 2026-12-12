#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7

static const int SH[8][7][2]={
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};

static int *rows;        /* P*7 cell ids */
static int P;
static int *cellStart;   /* NC+1 */
static int *cellList;    /* for each cell, list of placement ids */
static int *rowCell;     /* same as rows */

static int alive[40000];
static int colsize[NC];
static int occ[NC];
static int chosen[40000];
static int nchosen;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

/* place row p (assumes alive), returns nothing; records undo info implicitly by rebuild */
static void place(int p){
    int *c=&rows[p*7];
    chosen[nchosen++]=p;
    for(int i=0;i<7;i++){
        int cell=c[i];
        occ[cell]=1;
        for(int k=cellStart[cell];k<cellStart[cell+1];k++){
            int q=cellList[k];
            if(alive[q]){
                alive[q]=0;
                int *d=&rows[q*7];
                for(int j=0;j<7;j++) colsize[d[j]]--;
            }
        }
    }
}

/* reset state given pre-placed rows (list) */
static void reset(int *pre, int npre){
    for(int p=0;p<P;p++) alive[p]=1;
    for(int c=0;c<NC;c++){ colsize[c]=cellStart[c+1]-cellStart[c]; occ[c]=0; }
    nchosen=0;
    for(int i=0;i<npre;i++) place(pre[i]);
}

static int fill_random(int *out, int *pre, int npre){
    reset(pre,npre);
    for(;;){
        int bestc=-1, bestn=1<<30;
        for(int c=0;c<NC;c++){
            if(occ[c]) continue;
            int s=colsize[c];
            if(s<bestn){ bestn=s; bestc=c; if(s==0) break; }
        }
        if(getenv("DBG") && nchosen<=2){ fprintf(stderr,"step %d bestc %d bestn %d\n",nchosen,bestc,bestn);
          for(int c=0;c<8;c++) fprintf(stderr,"  cell %d occ %d colsize %d cnt %d\n",c,occ[c],colsize[c],cellStart[c+1]-cellStart[c]);
          for(int i=0;i<nchosen;i++){ fprintf(stderr,"  piece %d:",chosen[i]); for(int j=0;j<7;j++) fprintf(stderr," %d",rows[chosen[i]*7+j]); fprintf(stderr,"\n"); } }
        if(bestc<0 || bestn==0) break;
        /* choose random alive row covering bestc */
        int start=cellStart[bestc], end=cellStart[bestc+1];
        int cnt=0;
        for(int k=start;k<end;k++) if(alive[cellList[k]]) cnt++;
        if(cnt==0) break;
        int pick=(int)(xr()%cnt);
        int sel=-1;
        for(int k=start;k<end;k++){ if(alive[cellList[k]]){ if(pick--==0){sel=cellList[k];break;} } }
        place(sel);
    }
    memcpy(out,chosen,nchosen*sizeof(int));
    return nchosen;
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):60.0;
    unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
    rngstate = seed*2654435761ULL+88172645463325252ULL;
    /* build placements */
    int cap=40000;
    rows=malloc(sizeof(int)*cap*7);
    P=0;
    for(int s=0;s<8;s++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(SH[s][i][0]>mx)mx=SH[s][i][0]; if(SH[s][i][1]>my)my=SH[s][i][1]; }
        for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
            if(P>=cap){fprintf(stderr,"cap\n");exit(1);}
            for(int i=0;i<7;i++){
                int x=ox+SH[s][i][0], y=oy+SH[s][i][1];
                rows[P*7+i]=y*N+x;
            }
            P++;
        }
    }
    fprintf(stderr,"P=%d\n",P);
    /* cell lists */
    int *cnt=calloc(NC,sizeof(int));
    for(int p=0;p<P;p++) for(int i=0;i<7;i++) cnt[rows[p*7+i]]++;
    cellStart=malloc(sizeof(int)*(NC+1));
    int acc=0;
    for(int c=0;c<NC;c++){ cellStart[c]=acc; acc+=cnt[c]; }
    cellStart[NC]=acc;
    cellList=malloc(sizeof(int)*acc);
    int *fillp=calloc(NC,sizeof(int));
    for(int p=0;p<P;p++) for(int i=0;i<7;i++){ int c=rows[p*7+i]; cellList[cellStart[c]+fillp[c]++]=p; }

    int *sol=malloc(sizeof(int)*40000);
    int *best=malloc(sizeof(int)*40000);
    int bestn=0;
    int *cur=malloc(sizeof(int)*40000);
    int curn=0;
    clock_t t0=clock();
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iters++;
        int n;
        if(curn==0 || (xr()%100)<30){
            n=fill_random(sol,NULL,0);
            memcpy(cur,sol,n*sizeof(int)); curn=n;
        } else {
            /* ruin and recreate from cur */
            int r = 1 + (int)(xr()%8);
            /* choose r distinct indices to remove */
            int keep[40000]; int nk=0;
            int rem[40000]; for(int i=0;i<curn;i++) rem[i]=i;
            for(int i=0;i<r && i<curn;i++){ int j=i+(int)(xr()%(curn-i)); int t=rem[i];rem[i]=rem[j];rem[j]=t; }
            char *skip=calloc(curn,1);
            for(int i=0;i<r && i<curn;i++) skip[rem[i]]=1;
            for(int i=0;i<curn;i++) if(!skip[i]) keep[nk++]=cur[i];
            free(skip);
            int pre[40000]; memcpy(pre,keep,nk*sizeof(int));
            n=fill_random(sol,pre,nk);
            memcpy(cur,sol,n*sizeof(int)); curn=n;
        }
        if(curn>bestn){
            bestn=curn; memcpy(best,cur,bestn*sizeof(int));
            printf("best %d at iter %ld\n",bestn,iters); fflush(stdout);
            /* write file */
            FILE*f=fopen("/work/best.txt","w");
            for(int i=0;i<bestn;i++){
                int p=best[i];
                for(int j=0;j<7;j++){
                    int cell=rows[p*7+j];
                    fprintf(f,"%d %d ",cell%N,cell/N);
                }
                fprintf(f,"\n");
            }
            fclose(f);
        }
    }
    fprintf(stderr,"iters=%ld best=%d\n",iters,bestn);
    return 0;
}
