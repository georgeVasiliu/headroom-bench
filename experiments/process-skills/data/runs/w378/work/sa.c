#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef N
#define N 20
#endif
static int L[N][N];
static int pos[N][N];
static int cnt[N][N];
static long long score;
static long long bestscore = -1;

static inline int paircnt(int u,int v){
    const int *Lu=L[u], *Lv=L[v];
    const int *pu=pos[u];
    int c=0;
    for(int i=0;i<N;i++){
        int y=Lv[i];
        int j=pu[y];
        if(Lv[j]==Lu[i]) c++;
    }
    return c>>1;
}
static void fullrecount(void){
    score=0;
    for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ int c=paircnt(u,v); cnt[u][v]=c; score+=c; }
}
static void rebuildpos(void){
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) pos[r][L[r][c]]=c;
}
static void savebest(const char*path){
    if(score>bestscore){
        bestscore=score;
        FILE*f=fopen(path,"w");
        for(int r=0;r<N;r++){for(int c=0;c<N;c++) fprintf(f,c?" %d":"%d",L[r][c]); fprintf(f,"\n");}
        fclose(f);
    }
}
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }

static int oldrow1[N], oldrow2[N];
static int aff[N], affn;

static int old1[N], old2[N], o12;
static int apply_rowmove(int r1,int r2){
    int visited[N]; for(int i=0;i<N;i++) visited[i]=0;
    int bestcyc[N], blen=N+1;
    int cyc[N];
    for(int s0=0;s0<N;s0++){
        int x0=L[r1][s0];
        if(visited[x0]) continue;
        int x=x0, len=0;
        do{ visited[x]=1; cyc[len++]=x; x=L[r2][pos[r1][x]]; }while(x!=x0);
        if(len>=3 && len<blen){ blen=len; memcpy(bestcyc,cyc,sizeof(int)*len); }
    }
    if(blen>N) return 0;
    int clen=blen; memcpy(cyc,bestcyc,sizeof(int)*clen);
    int S[N], sn=0;
    for(int i=0;i<clen;i++) S[sn++]=pos[r1][cyc[i]];
    affn=0;
    for(int x=0;x<N;x++) if(x!=r1&&x!=r2) aff[affn++]=x;
    for(int i=0;i<affn;i++){ int x=aff[i]; old1[i]=paircnt(r1,x); old2[i]=paircnt(r2,x); }
    o12=paircnt(r1,r2);
    memcpy(oldrow1,L[r1],sizeof(oldrow1));
    memcpy(oldrow2,L[r2],sizeof(oldrow2));
    for(int i=0;i<sn;i++){ int c=S[i]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
    for(int i=0;i<sn;i++){ int c=S[i]; pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; }
    long long ns=score;
    for(int i=0;i<affn;i++){ int x=aff[i]; int c=paircnt(r1,x); int u=r1<x?r1:x, v=r1<x?x:r1; ns+=c-old1[i]; cnt[u][v]=c; }
    { int c=paircnt(r1,r2); ns+=c-o12; cnt[r1][r2]=c; }
    for(int i=0;i<affn;i++){ int x=aff[i]; int c=paircnt(r2,x); int u=r2<x?r2:x, v=r2<x?x:r2; ns+=c-old2[i]; cnt[u][v]=c; }
    score=ns;
    return 1;
}
static void undo_rowmove(int r1,int r2){
    memcpy(L[r1],oldrow1,sizeof(oldrow1));
    memcpy(L[r2],oldrow2,sizeof(oldrow2));
    for(int c=0;c<N;c++){ pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; }
    cnt[r1][r2]=o12;
    for(int i=0;i<affn;i++){ int x=aff[i]; cnt[r1<x?r1:x][r1<x?x:r1]=old1[i]; cnt[r2<x?r2:x][r2<x?x:r2]=old2[i]; }
    long long s=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) s+=cnt[u][v];
    score=s;
}
static void transpose(void){
    int T[N][N];
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) T[c][r]=L[r][c];
    memcpy(L,T,sizeof(L));
    rebuildpos(); fullrecount();
}
static void symmove(void){
    int s1=rndi(N), s2=rndi(N); if(s1==s2) return;
    int p1[N], colrow2[N];
    for(int r=0;r<N;r++){ p1[r]=pos[r][s1]; colrow2[pos[r][s2]]=r; }
    int start=rndi(N), cyc[N], cl=0, r=start;
    do{ cyc[cl++]=r; r=colrow2[p1[r]]; }while(r!=start && cl<N);
    if(r!=start || cl<2) return;
    for(int i=0;i<cl;i++){ int rr=cyc[i]; int a=p1[rr], b=pos[rr][s2]; int t=L[rr][a]; L[rr][a]=L[rr][b]; L[rr][b]=t; }
    rebuildpos(); fullrecount();
}

static int saveL[N][N];
static void savestate(void){ memcpy(saveL,L,sizeof(L)); }
static void restorestate(void){ memcpy(L,saveL,sizeof(L)); rebuildpos(); fullrecount(); }
int main(int argc,char**argv){
    const char*init=argv[1]; long long iters=atoll(argv[2]); rs=strtoull(argv[3],0,10); const char*outp=argv[4];
    int Lh = argc>5?atoi(argv[5]):5000;
    FILE*f=fopen(init,"r");
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad input\n");return 1;}
    fclose(f);
    rebuildpos(); fullrecount();
    savebest(outp);
    long long *hist=malloc(sizeof(long long)*Lh);
    for(int i=0;i<Lh;i++) hist[i]=score;
    long long hi=score;
    for(long long it=0; it<iters; it++){
        long long cur=score;
        int idx=(int)(it%Lh);
        long long v=hist[idx];
        unsigned long long t=rnd()%100000ULL;
        if(t<200){ transpose(); }
        else if(t<400){ savestate(); symmove(); if(!(score>=cur||score>=v)) restorestate(); }
        else {
            int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
            if(!apply_rowmove(r1,r2)) continue;
            if(!(score>=cur||score>=v)) undo_rowmove(r1,r2);
        }
        long long cs=score;
        hist[idx]=cs;
        if(cs>hi){ hi=cs; savebest(outp); }
    }
    fprintf(stderr,"final %lld best %lld\n",score,bestscore);
    return 0;
}
