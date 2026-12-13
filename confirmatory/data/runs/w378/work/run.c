#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define main sa_main
#include "sa.c"
#undef main

static int baseL[N][N];
static long long truescore(void){ rebuildpos(); int save=0; long long s=score; fullrecount(); (void)save; return score; }

int main(int argc,char**argv){
    const char*init=argv[1];
    long long per=atoll(argv[2]); int nrest=atoi(argv[3]); rs=strtoull(argv[4],0,10);
    const char*outp=argv[5]; int Lh=argc>6?atoi(argv[6]):5000; int pert=argc>7?atoi(argv[7]):3000;
    FILE*f=fopen(init,"r");
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad input\n");return 1;}
    fclose(f); rebuildpos(); fullrecount();
    savebest(outp);
    fprintf(stderr,"start %lld\n",score);
    long long *hist=malloc(sizeof(long long)*Lh);
    for(int rest=0; rest<nrest; rest++){
        /* reset to best known */
        FILE*g=fopen(outp,"r");
        for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(g,"%d",&L[r][c])!=1){fprintf(stderr,"reload fail\n");return 1;}
        fclose(g); rebuildpos(); fullrecount();
        long long bs=score;
        /* perturb */
        for(int k=0;k<pert;k++){
            int r1=rndi(N),r2=rndi(N); if(r1==r2) continue;
            apply_rowmove(r1,r2);
        }
        if(score<bestscore) { /* keep best file intact */ }
        for(int i=0;i<Lh;i++) hist[i]=score;
        long long hi=score;
        for(long long it=0; it<per; it++){
            long long cur=score; int idx=(int)(it%Lh); long long v=hist[idx];
            unsigned long long t=rnd()%100000ULL;
            if(t<200) transpose();
            else if(t<400){ savestate(); symmove(); if(!(score>=cur||score>=v)) restorestate(); }
            else { int r1=rndi(N),r2=rndi(N); if(r1==r2) continue;
                   if(!apply_rowmove(r1,r2)) continue;
                   if(!(score>=cur||score>=v)) undo_rowmove(r1,r2); }
            hist[idx]=score;
            if(score>hi){ hi=score; savebest(outp); }
        }
        fprintf(stderr,"restart %d: from %lld -> %lld (global best %lld)\n",rest,bs,hi,bestscore);
    }
    return 0;
}
