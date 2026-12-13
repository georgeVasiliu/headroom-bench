#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#ifndef NVAL
#define N 47
#else
#define N NVAL
#endif
#define NN (N*N)
#define NPMAX 20000

static int npl=0;
static unsigned short plcells[NPMAX][7];
static short plox[NPMAX], ploy[NPMAX], plbw[NPMAX], plbh[NPMAX];
static unsigned char plor[NPMAX];

static int nAt[NN];
static short at[NN][8];

static int cellStart[NN+1];
static short cellPl[NPMAX*7];

static int alive[NPMAX];
static int cnt[NN];
static unsigned char occ[NN];

static short curPieces[NPMAX]; static int ncur=0;
static short bestPieces[NPMAX]; static int nbest=0;
static int bestN=0;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned int)(rngstate>>11); }

static int SH[8][7][2];
static int nsh=0;

static void build(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    // generate 8 orientations (rotations + reflections), normalized
    int gens[8][7][2]; int ngen=0;
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        // rotate: (x,y)->(y,-x)
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
        for(int refl=0;refl<2;refl++){
            for(int i=0;i<7;i++){gens[ngen][i][0]=cur[i][0];gens[ngen][i][1]=refl?-cur[i][1]:cur[i][1];}
            ngen++;
        }
    }
    // normalize each, dedupe via sorting cells
    for(int g=0;g<ngen;g++){
        int mnx=1000,mny=1000;
        for(int i=0;i<7;i++){ if(gens[g][i][0]<mnx)mnx=gens[g][i][0]; if(gens[g][i][1]<mny)mny=gens[g][i][1]; }
        int c[7][2]; for(int i=0;i<7;i++){c[i][0]=gens[g][i][0]-mnx;c[i][1]=gens[g][i][1]-mny;}
        // sort
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t0=c[i][0],t1=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=t0;c[j][1]=t1;}
        int dup=0;
        for(int s=0;s<nsh;s++){int eq=1;for(int i=0;i<7;i++) if(SH[s][i][0]!=c[i][0]||SH[s][i][1]!=c[i][1]){eq=0;break;} if(eq){dup=1;break;}}
        if(!dup){ for(int i=0;i<7;i++){SH[nsh][i][0]=c[i][0];SH[nsh][i][1]=c[i][1];} nsh++; }
    }
    // build placements
    for(int s=0;s<nsh;s++){
        int bw=0,bh=0;
        for(int i=0;i<7;i++){ if(SH[s][i][0]+1>bw)bw=SH[s][i][0]+1; if(SH[s][i][1]+1>bh)bh=SH[s][i][1]+1; }
        for(int oy=0;oy+bh<=N;oy++) for(int ox=0;ox+bw<=N;ox++){
            int pid=npl++;
            plox[pid]=ox; ploy[pid]=oy; plbw[pid]=bw; plbh[pid]=bh; plor[pid]=s;
            for(int i=0;i<7;i++) plcells[pid][i]=(unsigned short)((SH[s][i][0]+ox)*N+(SH[s][i][1]+oy));
            int corner=oy*N+ox;
            at[corner][nAt[corner]++]=pid;
        }
    }
    // CSR
    int ccount[NN]; memset(ccount,0,sizeof(ccount));
    for(int p=0;p<npl;p++) for(int i=0;i<7;i++) ccount[plcells[p][i]]++;
    int tot=0; for(int c=0;c<NN;c++){cellStart[c]=tot; tot+=ccount[c];}
    cellStart[NN]=tot;
    int pos[NN]; memcpy(pos,cellStart,sizeof(pos));
    for(int p=0;p<npl;p++) for(int i=0;i<7;i++) cellPl[pos[plcells[p][i]]++]=(short)p;
}

// place/remove a piece
static inline void doplace(int pid){ for(int i=0;i<7;i++) occ[plcells[pid][i]]=1; }
static inline void dounplace(int pid){ for(int i=0;i<7;i++) occ[plcells[pid][i]]=0; }

// greedy fill of window (x0,y0,w,h). placements limited to region expanded by 3.
// returns list of pids in out[], return count. Leaves occ modified! caller must revert.
static short dead[NN]; static int ndead;
static short outbuf[NPMAX];

static int window_greedy(int x0,int y0,int w,int h, short *out){
    int rx0=x0-3; if(rx0<0)rx0=0;
    int ry0=y0-3; if(ry0<0)ry0=0;
    int rx1=x0+w+3; if(rx1>N)rx1=N;
    int ry1=y0+h+3; if(ry1>N)ry1=N;
    int i,j;
    ndead=0;
    // alive
    for(i=0;i<npl;i++) alive[i]=0;
    for(int y=ry0;y<ry1;y++) for(int x=rx0;x<rx1;x++){
        int corner=y*N+x; int na=nAt[corner];
        for(int t=0;t<na;t++){
            int pid=at[corner][t];
            if(plox[pid]+plbw[pid]>rx1||ploy[pid]+plbh[pid]>ry1) continue;
            int ok=1;
            for(int k=0;k<7;k++) if(occ[plcells[pid][k]]){ok=0;break;}
            if(ok) alive[pid]=1;
        }
    }
    // initial cnt for window cells
    for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){
        int c=y*N+x;
        if(occ[c]){cnt[c]=-1;continue;}
        int s=cellStart[c],e=cellStart[c+1],k=0;
        for(int q=s;q<e;q++) if(alive[cellPl[q]])k++;
        cnt[c]=k;
    }
    int nout=0;
    while(1){
        int bc=1<<30,best=-1;
        for(int y=y0;y<y0+h;y++){
            int row=y*N;
            for(int x=x0;x<x0+w;x++){
                int c=row+x;
                if(occ[c])continue;
                if(cnt[c]<bc){bc=cnt[c];best=c;if(bc==0)goto found;}
            }
        }
        found:
        if(best<0) break;
        if(bc==0){ occ[best]=2; dead[ndead++]=(short)best; continue; }
        // pick random alive placement containing best
        int s=cellStart[best],e=cellStart[best+1],k=0,chosen=-1;
        for(int q=s;q<e;q++){ int pid=cellPl[q]; if(alive[pid]){ k++; if(rnd()%(unsigned)k==0) chosen=pid; } }
        if(chosen<0){ occ[best]=2; dead[ndead++]=(short)best; continue; }
        doplace(chosen); out[nout++]=(short)chosen;
        for(int t=0;t<7;t++){
            int d=plcells[chosen][t];
            int s2=cellStart[d],e2=cellStart[d+1];
            for(int q=s2;q<e2;q++){
                int pid=cellPl[q];
                if(alive[pid]){
                    alive[pid]=0;
                    for(int u=0;u<7;u++){ int e3=plcells[pid][u]; if(!occ[e3]){ if(cnt[e3]>0) cnt[e3]--; } }
                }
            }
        }
    }
    return nout;
}


// ---------------- DFS window optimizer ----------------
static int dfs_best, dfs_bestn;
static short dfs_bestlist[NPMAX];
static short dfs_cur[NPMAX]; static int dfs_curn;
static long dfs_nodes, dfs_budget;
static int dfs_x0,dfs_y0,dfs_w,dfs_h;
static int dfs_rx0,dfs_ry0,dfs_rx1,dfs_ry1;

static void dfs(int pieces,int freew,int start){
    if(++dfs_nodes > dfs_budget) return;
    int idx=-1,c=-1;
    for(int i=start;i<dfs_w*dfs_h;i++){
        int x=dfs_x0+i%dfs_w, y=dfs_y0+i/dfs_w;
        int cc=y*N+x;
        if(!occ[cc]){idx=i;c=cc;break;}
    }
    if(c<0){
        if(pieces>dfs_best){ dfs_best=pieces; dfs_bestn=dfs_curn; memcpy(dfs_bestlist,dfs_cur,sizeof(short)*pieces); }
        return;
    }
    if(pieces + freew/7 <= dfs_best) return;
    for(int q=cellStart[c];q<cellStart[c+1];q++){
        int pid=cellPl[q];
        if(plox[pid]<dfs_rx0||ploy[pid]<dfs_ry0||plox[pid]+plbw[pid]>dfs_rx1||ploy[pid]+plbh[pid]>dfs_ry1) continue;
        int ok=1;
        for(int k=0;k<7;k++) if(occ[plcells[pid][k]]){ok=0;break;}
        if(!ok) continue;
        for(int k=0;k<7;k++) occ[plcells[pid][k]]=1;
        dfs_cur[dfs_curn++]=pid;
        dfs(pieces+1,freew-7,idx+1);
        dfs_curn--;
        for(int k=0;k<7;k++) occ[plcells[pid][k]]=0;
        if(dfs_nodes>dfs_budget) return;
    }
    occ[c]=2;
    dfs(pieces,freew-1,idx+1);
    occ[c]=0;
}

static int dfs_window(int x0,int y0,int w,int h,long budget,short *out){
    dfs_x0=x0;dfs_y0=y0;dfs_w=w;dfs_h=h;
    dfs_rx0=x0-3; if(dfs_rx0<0)dfs_rx0=0;
    dfs_ry0=y0-3; if(dfs_ry0<0)dfs_ry0=0;
    dfs_rx1=x0+w+3; if(dfs_rx1>N)dfs_rx1=N;
    dfs_ry1=y0+h+3; if(dfs_ry1>N)dfs_ry1=N;
    int freew=0;
    for(int y=y0;y<y0+h;y++){int row=y*N; for(int x=x0;x<x0+w;x++) if(!occ[row+x]) freew++;}
    dfs_best=-1; dfs_bestn=0; dfs_curn=0; dfs_nodes=0; dfs_budget=budget;
    dfs(0,freew,0);
    memcpy(out,dfs_bestlist,sizeof(short)*dfs_bestn);
    return dfs_bestn;
}

static void revert(short *out,int nout){
    for(int i=0;i<nout;i++) dounplace(out[i]);
    for(int i=0;i<ndead;i++) occ[dead[i]]=0;
    ndead=0;
}

static void save(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<nbest;i++){
        int pid=bestPieces[i];
        for(int k=0;k<7;k++){ int c=plcells[pid][k]; fprintf(f,"%d %d ",c/N,c%N); }
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 20.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
    rngstate = seed*2862933555777941757ULL+3037000493ULL;
    build();
    fprintf(stderr,"placements %d orientations %d\n",npl,nsh);
    clock_t t0=clock();
    // initial
    memset(occ,0,sizeof(occ)); ncur=0;
    int n=window_greedy(0,0,N,N,curPieces); ncur=n;
    for(int i=0;i<ncur;i++) doplace(curPieces[i]);
    ndead=0;
    nbest=ncur; memcpy(bestPieces,curPieces,sizeof(short)*ncur); bestN=ncur;
    save("sol_best.txt");
    fprintf(stderr,"init %d\n",ncur);
    long long iter=0;
    long dfsbudget = argc>3? atol(argv[3]) : 20000;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        if(ncur < bestN-6){
            memset(occ,0,sizeof(occ)); ncur=0;
            for(int i=0;i<nbest;i++){ curPieces[ncur++]=bestPieces[i]; doplace(bestPieces[i]); }
            continue;
        }
        if(ncur<30|| (rnd()%3000)<3){
            // full restart
            memset(occ,0,sizeof(occ)); ncur=0;
            int nn=window_greedy(0,0,N,N,curPieces); ncur=nn;
            for(int i=0;i<ncur;i++) doplace(curPieces[i]); ndead=0;
            continue;
        }
        int w = 5 + rnd()%11;  // 5..15
        int h = 5 + rnd()%11;
        int x0,y0;
        if((rnd()%100)<65){
            // center on a random hole
            int tries=0,found=0;
            while(tries<200){ int c=rnd()%NN; if(!occ[c]){ int hx=c/N,hy=c%N; x0=hx-w/2; y0=hy-h/2; found=1; break;} tries++; }
            if(!found){ x0=rnd()%(N-w+1); y0=rnd()%(N-h+1); }
            if(x0<0)x0=0; if(y0<0)y0=0; if(x0>N-w)x0=N-w; if(y0>N-h)y0=N-h;
        } else { x0 = rnd()%(N-w+1); y0 = rnd()%(N-h+1); }
        // remove pieces intersecting window
        short removed[NPMAX]; int nrem=0;
        short keep[NPMAX]; int nkeep=0;
        for(int i=0;i<ncur;i++){
            int pid=curPieces[i]; int hit=0;
            for(int k=0;k<7;k++){ int c=plcells[pid][k]; int x=c/N,y=c%N; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;} }
            if(hit) removed[nrem++]=(short)pid; else keep[nkeep++]=pid;
        }
        if(nrem==0){ continue; }
        for(int i=0;i<nrem;i++) dounplace(removed[i]);
        short bestout[NPMAX]; int bestc=-1;
        if(w*h<=170){
            bestc = dfs_window(x0,y0,w,h,dfsbudget,bestout);
            revert(bestout,bestc);
        } else {
            int R = 3;
            for(int r=0;r<R;r++){
                int nn=window_greedy(x0,y0,w,h,outbuf);
                if(nn>bestc){ bestc=nn; memcpy(bestout,outbuf,sizeof(short)*nn); }
                revert(outbuf,nn);
            }
        }
        int accept = (bestc>=nrem);
        if(accept){
            memcpy(curPieces,keep,sizeof(short)*nkeep);
            ncur=nkeep;
            for(int i=0;i<bestc;i++){ int pid=bestout[i]; doplace(pid); curPieces[ncur++]=(short)pid; }
            if(ncur>bestN){ bestN=ncur; nbest=ncur; memcpy(bestPieces,curPieces,sizeof(short)*ncur); save("sol_best.txt"); fprintf(stderr,"iter %lld best %d\n",iter,bestN); }
        } else {
            for(int i=0;i<nrem;i++) doplace(removed[i]);
        }
        if(iter%20000==0) fprintf(stderr,"iter %lld cur %d best %d t %.1f\n",iter,ncur,bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
    fprintf(stderr,"done iter %lld best %d\n",iter,bestN);
    save("sol_best.txt");
    return 0;
}
