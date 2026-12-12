#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define MAXP 400
#define MAXNODES 20000
int occ[N][N];
int pcs[MAXP][7][2]; int npcs;
int bestpcs[MAXP][7][2]; int nbest=-1;
int shapes[8][7][2] = {
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
int sz[MAXNODES],L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],colof[MAXNODES],rowid_[MAXNODES];
int nnodes,root;
int regionid[N][N]; int regcellx[500],regcelly[500],nreg;
int plcell[4000][7]; int npl;
int chosen[300]; int nchosen;
int solsel[300]; int nsolsel;
int bestn;
int maxholes, holesused, uncovered; int timeout_;
long long nodes; long long nodelimit;
unsigned int rngstate=12345;
static unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate; }
int nn(int x){return x;}
void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; sz[colof[j]]--; }
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ sz[colof[j]]++; U[D[j]]=j; D[U[j]]=j; }
    L[R[c]]=c; R[L[c]]=c;
}
int search(){
    nodes++;
    if(nodes>nodelimit){timeout_=1;return 0;}
    if(R[root]==root){
        if(nchosen>bestn){ bestn=nchosen; nsolsel=nchosen; for(int i=0;i<nchosen;i++) solsel[i]=chosen[i]; }
        return 1;
    }
    if((uncovered-(maxholes-holesused))%7!=0) return 0;
    int bc=-1,bs=1<<30;
    for(int c=R[root];c!=root;c=R[c]) if(sz[c]<bs){ bs=sz[c]; bc=c; if(bs<=1) break; }
    int c=bc;
    int nrows=0; int rows[4000];
    for(int i=D[c];i!=c;i=D[i]) rows[nrows++]=i;
    // shuffle rows
    for(int k=nrows-1;k>0;k--){int j=rnd()%(k+1); int t=rows[k];rows[k]=rows[j];rows[j]=t;}
    for(int pass=0;pass<2;pass++) for(int t=0;t<nrows;t++){
        int i=rows[t]; int ishole=(rowid_[i]<0);
        if((pass==0)==ishole) continue;
        if(ishole && holesused>=maxholes) continue;
        cover(c);
        for(int j=R[i];j!=i;j=R[j]) cover(colof[j]);
        if(ishole){ holesused++; uncovered--; } else { chosen[nchosen++]=rowid_[i]; uncovered-=7; }
        int r=search(); if(r) return 1;
        if(!ishole) nchosen--; else holesused--;
        uncovered += ishole?1:7;
        for(int j=L[i];j!=i;j=L[j]) uncover(colof[j]);
        uncover(c);
        if(timeout_) return 0;
    }
    return 0;
}
// region: list of cells; build dlx and solve; returns 1 if found (fills solsel/nbest)
int solve_region(int nrc, int *rx, int *ry, int mh){
    nreg=nrc;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) regionid[i][j]=-1;
    for(int i=0;i<nrc;i++){ regcellx[i]=rx[i]; regcelly[i]=ry[i]; regionid[ry[i]][rx[i]]=i; }
    nnodes=0; root=nnodes++;
    for(int c=0;c<nrc;c++){ int h=nnodes++; sz[h]=0; colof[h]=h; L[h]=(c==0)?root:(h-1); R[L[h]]=h; U[h]=D[h]=h; rowid_[h]=-1; }
    R[nnodes-1]=root; L[root]=nnodes-1;
    npl=0;
    for(int s=0;s<8;s++){
        int mnx=99,mny=99,mxx=-99,mxy=-99;
        for(int k=0;k<7;k++){ if(shapes[s][k][0]<mnx)mnx=shapes[s][k][0]; if(shapes[s][k][1]<mny)mny=shapes[s][k][1]; if(shapes[s][k][0]>mxx)mxx=shapes[s][k][0]; if(shapes[s][k][1]>mxy)mxy=shapes[s][k][1]; }
        for(int dx=-mnx;dx<N-mxx;dx++) for(int dy=-mny;dy<N-mxy;dy++){
            int ok=1,cells[7];
            for(int k=0;k<7;k++){ int x=shapes[s][k][0]+dx,y=shapes[s][k][1]+dy; if(regionid[y][x]<0){ok=0;break;} cells[k]=y*N+x; }
            if(!ok) continue;
            int first=-1,prev=-1;
            for(int k=0;k<7;k++){ plcell[npl][k]=cells[k];
                int c=regionid[cells[k]/N][cells[k]%N]; int hd;
                // header node for column c is node 1+c
                hd=1+c;
                int n2=nnodes++; colof[n2]=hd; rowid_[n2]=npl;
                U[n2]=U[hd]; D[n2]=hd; D[U[hd]]=n2; U[hd]=n2; sz[hd]++;
                if(first<0){first=n2;prev=n2;L[n2]=n2;R[n2]=n2;} else {L[n2]=prev;R[prev]=n2;R[n2]=first;L[first]=n2;prev=n2;}
            }
            npl++;
        }
    }
    for(int c=0;c<nrc;c++){ int one=regcelly[c]*N+regcellx[c]; int hd=1+c;
        int n2=nnodes++; colof[n2]=hd; rowid_[n2]=-1;
        U[n2]=U[hd]; D[n2]=hd; D[U[hd]]=n2; U[hd]=n2; sz[hd]++;
        L[n2]=n2;R[n2]=n2; (void)one;
    }
    maxholes=mh; holesused=0; uncovered=nrc; nchosen=0; bestn=-1; nodes=0; timeout_=0; nodelimit=MAXNODES;
    search();
    return bestn>0 || (bestn>=0 && nrc==0);
}
int load(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return 0;
    char line[512]; npcs=0;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) occ[i][j]=-1;
    while(fgets(line,sizeof line,f)){
        int v[14],k=0; char*p=line;
        while(k<14 && sscanf(p,"%d",&v[k])==1){ k++; while(*p==' '||*p=='\n')p++; while(*p>='0'&&*p<='9')p++; }
        if(k<14) continue;
        for(int j=0;j<7;j++){ pcs[npcs][j][0]=v[2*j]; pcs[npcs][j][1]=v[2*j+1]; occ[v[2*j+1]][v[2*j]]=npcs; }
        npcs++;
    }
    fclose(f); return npcs;
}
void save(const char*fn,int np,int (*P)[7][2]){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<np;i++){ for(int k=0;k<7;k++) fprintf(f,"%d %d ",P[i][k][0],P[i][k][1]); fprintf(f,"\n"); }
    fclose(f);
}
int main(int argc,char**argv){
    double tlimit=atof(argv[1]); rngstate=atoi(argv[2]);
    int wmin=atoi(argv[3]),wmax=atoi(argv[4]);
    load("fixed.txt");
    printf("start pieces %d\n",npcs);
    double t0=(double)clock()/CLOCKS_PER_SEC;
    long long iters=0, improved=0;
    int bestcount=npcs;
    memcpy(bestpcs,pcs,sizeof(pcs)); nbest=npcs;
    int rxc[500],ryc[500];
    while(1){
        if((iters&63)==0 && (double)clock()/CLOCKS_PER_SEC-t0>tlimit) break;
        iters++;
        int w=wmin+rnd()%(wmax-wmin+1), h=wmin+rnd()%(wmax-wmin+1);
        int x0=rnd()%(N-w+1), y0=rnd()%(N-h+1);
        // remove pieces intersecting window
        int keep[MAXP]; int nk=0; int nrem=0;
        static int removedIdx[MAXP];
        for(int i=0;i<npcs;i++){
            int hit=0;
            for(int k=0;k<7;k++){ int x=pcs[i][k][0],y=pcs[i][k][1]; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;} }
            if(hit){ removedIdx[nrem++]=i; }
            else keep[nk++]=i;
        }
        if(nrem==0) continue;
        // compute bbox
        int bx0=x0,by0=y0,bx1=x0+w-1,by1=y0+h-1;
        for(int t=0;t<nrem;t++){ int i=removedIdx[t]; for(int k=0;k<7;k++){ int x=pcs[i][k][0],y=pcs[i][k][1];
            if(x<bx0)bx0=x; if(y<by0)by0=y; if(x>bx1)bx1=x; if(y>by1)by1=y; } }
        // temporarily clear removed pieces
        for(int t=0;t<nrem;t++){ int i=removedIdx[t]; for(int k=0;k<7;k++) occ[pcs[i][k][1]][pcs[i][k][0]]=-1; }
        // free cells in bbox
        int nrc=0;
        for(int y=by0;y<=by1;y++) for(int x=bx0;x<=bx1;x++) if(occ[y][x]<0){ rxc[nrc]=x; ryc[nrc]=y; nrc++; }
        int cur_holes = nrc-7*nrem;
        int target = cur_holes>0? cur_holes-1 : 0;
        int found=0;
        if(solve_region(nrc,rxc,ryc,target)) found=1;
        else if(cur_holes>0 && solve_region(nrc,rxc,ryc,cur_holes)) found=1;
        else if(cur_holes==0) { /* try diversification with 0 holes again - already tried */ }
        if(found && bestn>0){
            // build new piece list: kept pieces + solsel
            int np2=0;
            static int newpcs[MAXP][7][2];
            for(int t=0;t<nk;t++){ int i=keep[t]; for(int k=0;k<7;k++){ newpcs[np2][k][0]=pcs[i][k][0]; newpcs[np2][k][1]=pcs[i][k][1]; } np2++; }
            for(int t=0;t<nsolsel;t++){ for(int k=0;k<7;k++){ newpcs[np2][k][0]=plcell[solsel[t]][k]%N; newpcs[np2][k][1]=plcell[solsel[t]][k]/N; } np2++; }
            // apply
            npcs=np2; memcpy(pcs,newpcs,sizeof(int)*7*2*np2);
            for(int i=0;i<N;i++) for(int j=0;j<N;j++) occ[i][j]=-1;
            for(int i=0;i<npcs;i++) for(int k=0;k<7;k++) occ[pcs[i][k][1]][pcs[i][k][0]]=i;
            if(npcs>bestcount){ bestcount=npcs; improved++; memcpy(bestpcs,pcs,sizeof(int)*7*2*npcs); nbest=npcs;
                save("lns_best.txt",nbest,bestpcs);
                printf("iter %lld pieces %d\n",iters,npcs); fflush(stdout);
            }
        } else {
            // restore
            for(int t=0;t<nrem;t++){ int i=removedIdx[t]; for(int k=0;k<7;k++) occ[pcs[i][k][1]][pcs[i][k][0]]=i; }
        }
    }
    printf("done iters=%lld best=%d\n",iters,bestcount);
    save("lns_best.txt",nbest,bestpcs);
    return 0;
}
